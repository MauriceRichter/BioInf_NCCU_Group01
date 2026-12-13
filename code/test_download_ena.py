import csv
import hashlib
import tempfile
import threading
import unittest
from contextlib import redirect_stderr, redirect_stdout
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from io import StringIO
from pathlib import Path
from unittest.mock import patch

import download_ena
from download_ena import (
    DownloadError,
    RemoteFile,
    download_file,
    load_run_accessions,
    main,
    parse_filereport,
)


CONTENT = {
    "/SRR123_1.fastq.gz": b"read one " * 5000,
    "/SRR123_2.fastq.gz": b"read two " * 5000,
}


class RangeHandler(BaseHTTPRequestHandler):
    """Serves CONTENT and honours "Range: bytes=N-" like ENA does."""

    def do_GET(self) -> None:
        body = CONTENT.get(self.path)
        if body is None:
            self.send_error(404)
            return
        start = 0
        range_header = self.headers.get("Range")
        if range_header:
            start = int(range_header.split("=")[1].rstrip("-"))
            self.send_response(206)
        else:
            self.send_response(200)
        self.send_header("Content-Length", str(len(body) - start))
        self.end_headers()
        self.wfile.write(body[start:])

    def log_message(self, *args) -> None:
        pass


def md5(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


class ServerTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), RangeHandler)
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()
        cls.base = f"http://127.0.0.1:{cls.server.server_address[1]}"

    @classmethod
    def tearDownClass(cls) -> None:
        cls.server.shutdown()
        cls.server.server_close()

    def remote(self, mate: int, checksum: str | None = None) -> RemoteFile:
        body = CONTENT[f"/SRR123_{mate}.fastq.gz"]
        return RemoteFile(
            "SRR123",
            mate,
            f"{self.base}/SRR123_{mate}.fastq.gz",
            checksum or md5(body),
            len(body),
        )


class FilereportTests(unittest.TestCase):
    def test_keeps_only_paired_mates_and_adds_https(self) -> None:
        report = [
            {
                "run_accession": "SRR123",
                "fastq_ftp": "ftp.sra.ebi.ac.uk/x/SRR123.fastq.gz;"
                "ftp.sra.ebi.ac.uk/x/SRR123_1.fastq.gz;"
                "ftp.sra.ebi.ac.uk/x/SRR123_2.fastq.gz",
                "fastq_md5": "AA;BB;CC",
                "fastq_bytes": "1;2;3",
            }
        ]
        files = parse_filereport("SRR123", report)
        self.assertEqual([file.mate for file in files], [1, 2])
        self.assertEqual(files[0].url, "https://ftp.sra.ebi.ac.uk/x/SRR123_1.fastq.gz")
        self.assertEqual((files[1].md5, files[1].size), ("cc", 3))

    def test_rejects_runs_without_both_mates(self) -> None:
        report = [
            {
                "run_accession": "SRR123",
                "fastq_ftp": "ftp.sra.ebi.ac.uk/x/SRR123.fastq.gz",
                "fastq_md5": "AA",
                "fastq_bytes": "1",
            }
        ]
        with self.assertRaisesRegex(DownloadError, "both _1 and _2"):
            parse_filereport("SRR123", report)


class SampleSheetTests(unittest.TestCase):
    def test_filters_runs_and_rejects_unknown(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "samples.csv"
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["run_accession", "library_layout"])
                writer.writerow(["SRR1", "PAIRED"])
                writer.writerow(["SRR2", "PAIRED"])
            self.assertEqual(load_run_accessions(path, {"SRR2"}), ["SRR2"])
            with self.assertRaisesRegex(DownloadError, "Not in the sample sheet"):
                load_run_accessions(path, {"SRR9"})

    def test_project_sample_sheet_has_20_runs(self) -> None:
        self.assertEqual(len(load_run_accessions(download_ena.DEFAULT_SAMPLE_SHEET)), 20)


class DownloadTests(ServerTestCase):
    def test_downloads_and_verifies(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            raw_dir = Path(directory)
            with redirect_stdout(StringIO()):
                path = download_file(self.remote(1), raw_dir, retries=1)
            self.assertEqual(path.read_bytes(), CONTENT["/SRR123_1.fastq.gz"])
            self.assertFalse((raw_dir / "SRR123_1.fastq.gz.partial").exists())

    def test_resumes_a_partial_download(self) -> None:
        body = CONTENT["/SRR123_2.fastq.gz"]
        with tempfile.TemporaryDirectory() as directory:
            raw_dir = Path(directory)
            (raw_dir / "SRR123_2.fastq.gz.partial").write_bytes(body[:1234])
            with redirect_stdout(StringIO()) as output:
                path = download_file(self.remote(2), raw_dir, retries=1)
            self.assertIn("resuming", output.getvalue())
            self.assertEqual(path.read_bytes(), body)

    def test_md5_mismatch_leaves_no_final_file(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            raw_dir = Path(directory)
            with redirect_stdout(StringIO()):
                with self.assertRaisesRegex(DownloadError, "MD5"):
                    download_file(self.remote(1, "0" * 32), raw_dir, retries=1)
            self.assertFalse((raw_dir / "SRR123_1.fastq.gz").exists())


class MainTests(ServerTestCase):
    def run_main(self, directory: str, *extra: str) -> tuple[int, str]:
        sheet = Path(directory) / "samples.csv"
        sheet.write_text("run_accession,library_layout\nSRR123,PAIRED\n")
        files = [self.remote(1), self.remote(2)]
        output = StringIO()
        with patch("download_ena.query_ena", return_value=files):
            with redirect_stdout(output), redirect_stderr(output):
                code = main(
                    [
                        "--sample-sheet",
                        str(sheet),
                        "--raw-dir",
                        str(Path(directory) / "raw"),
                        "--retries",
                        "1",
                        *extra,
                    ]
                )
        return code, output.getvalue()

    def test_dry_run_downloads_nothing(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            code, output = self.run_main(directory, "--dry-run")
            self.assertEqual(code, 0)
            self.assertIn("2 file(s)", output)
            self.assertFalse((Path(directory) / "raw").exists())

    def test_downloads_only_the_missing_mate_then_skips(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            raw_dir = Path(directory) / "raw"
            raw_dir.mkdir()
            (raw_dir / "SRR123_1.fastq.gz").write_bytes(b"made by prepare_data.py")

            code, output = self.run_main(directory)
            self.assertEqual(code, 0, output)
            self.assertIn("will download 1 file(s)", output)
            self.assertEqual(
                (raw_dir / "SRR123_1.fastq.gz").read_bytes(), b"made by prepare_data.py"
            )
            self.assertEqual(
                (raw_dir / "SRR123_2.fastq.gz").read_bytes(), CONTENT["/SRR123_2.fastq.gz"]
            )

            code, output = self.run_main(directory, "--verify-existing")
            self.assertEqual(code, 0)
            self.assertIn("already present", output)
            self.assertIn("MD5 differs from ENA", output)
            self.assertIn("SRR123_1.fastq.gz", output)


if __name__ == "__main__":
    unittest.main()
