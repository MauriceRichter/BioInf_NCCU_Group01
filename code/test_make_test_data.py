"""Tests for make_test_data.py (with a fake fastq-dump) and s3_download_reference.py
(with a local HTTP server)."""

from __future__ import annotations

import contextlib
import csv
import gzip
import hashlib
import http.server
import io
import os
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

import s3_download_reference
import make_test_data
from s1_s2_prepare_data import PreparationError

FAKE_FASTQ_DUMP = f"""#!{sys.executable}
# Stand-in for `fastq-dump -X N --split-files --gzip --outdir DIR ACCESSION`.
import gzip, os, pathlib, sys
args = sys.argv[1:]
limit = int(args[args.index("-X") + 1])
out = pathlib.Path(args[args.index("--outdir") + 1])
accession = args[-1]
mode = os.environ.get("FAKE_MODE", "ok")
counter = pathlib.Path(os.environ["FAKE_COUNTER"])
calls = int(counter.read_text()) if counter.exists() else 0
counter.write_text(str(calls + 1))
if mode == "always_fail" or (mode == "fail_twice" and calls < 2):
    print("2026-12-15 err: connection failed while reading from NCBI", file=sys.stderr)
    sys.exit(3)
total = min(limit, int(os.environ.get("FAKE_TOTAL", "1000")))
for mate in (1, 2):
    if mode == "missing_mate" and mate == 2:
        continue
    name = "OTHER" if mode == "unpaired" and mate == 2 else accession
    with gzip.open(out / f"{{accession}}_{{mate}}.fastq.gz", "wt") as handle:
        for i in range(1, total + 1):
            handle.write(f"@{{name}}.{{i}} x length=4\\nACGT\\n+{{name}}.{{i}}\\nIIII\\n")
"""


class MakeTestDataTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        self.out = self.dir / "out"
        self.out.mkdir()
        fake = self.dir / "fake-fastq-dump"
        fake.write_text(FAKE_FASTQ_DUMP)
        fake.chmod(0o755)
        self.counter = self.dir / "calls"
        for patcher in (
            mock.patch.object(make_test_data, "FASTQ_DUMP", str(fake)),
            mock.patch.object(make_test_data.time, "sleep"),
            mock.patch.dict(os.environ, {"FAKE_COUNTER": str(self.counter), "FAKE_MODE": "ok"}),
        ):
            patcher.start()
            self.addCleanup(patcher.stop)

    def calls(self) -> int:
        return int(self.counter.read_text()) if self.counter.exists() else 0

    def run_quietly(self, *args, **kwargs):
        with contextlib.redirect_stdout(io.StringIO()) as log:
            result = make_test_data.make_run(*args, **kwargs)
        return result, log.getvalue()

    def test_keeps_first_reads_of_both_mates(self):
        kept, _ = self.run_quietly("SRR1", self.out, 10, retries=1, timeout=60)
        self.assertEqual(kept, 10)
        self.assertEqual(sorted(p.name for p in self.out.iterdir()), ["SRR1_1.fastq.gz", "SRR1_2.fastq.gz"])
        lines = gzip.decompress((self.out / "SRR1_2.fastq.gz").read_bytes()).decode().splitlines()
        self.assertEqual((len(lines), lines[0].split()[0], lines[-4].split()[0]), (40, "@SRR1.1", "@SRR1.10"))

    def test_short_run_keeps_all_reads(self):
        with mock.patch.dict(os.environ, {"FAKE_TOTAL": "3"}):
            kept, _ = self.run_quietly("SRR2", self.out, 10, retries=1, timeout=60)
        self.assertEqual(kept, 3)

    def test_failed_download_is_retried(self):
        with mock.patch.dict(os.environ, {"FAKE_MODE": "fail_twice"}):
            kept, log = self.run_quietly("SRR3", self.out, 5, retries=5, timeout=60)
        self.assertEqual((kept, self.calls()), (5, 3))
        self.assertIn("connection failed while reading from NCBI; retry 1/4", log)
        self.assertEqual(make_test_data.time.sleep.call_count, 2)

    def test_gives_up_after_retries_and_leaves_nothing(self):
        with mock.patch.dict(os.environ, {"FAKE_MODE": "always_fail"}), \
                self.assertRaisesRegex(PreparationError, "gave up after 2 attempts"):
            self.run_quietly("SRR4", self.out, 5, retries=2, timeout=60)
        self.assertEqual(list(self.out.iterdir()), [])

    def test_unpaired_reads_are_rejected_without_retry(self):
        with mock.patch.dict(os.environ, {"FAKE_MODE": "unpaired"}), \
                self.assertRaisesRegex(PreparationError, "not paired"):
            self.run_quietly("SRR5", self.out, 5, retries=5, timeout=60)
        self.assertEqual((self.calls(), list(self.out.iterdir())), (1, []))

    def test_missing_mate_is_rejected(self):
        with mock.patch.dict(os.environ, {"FAKE_MODE": "missing_mate"}), \
                self.assertRaisesRegex(PreparationError, "both mates"):
            self.run_quietly("SRR6", self.out, 5, retries=1, timeout=60)

    def test_read_names_with_mate_suffix_pair_up(self):
        for mate in (1, 2):
            with gzip.open(self.dir / f"R_{mate}.fastq.gz", "wt") as handle:
                handle.write(f"@R.1/{mate} x\nACGT\n+\nIIII\n")
        self.assertEqual(make_test_data.check_pair(self.dir / "R_1.fastq.gz", self.dir / "R_2.fastq.gz"), 1)

    def test_main_skips_existing_runs_and_reports_failures(self):
        sheet = self.dir / "sheet.csv"
        sheet.write_text(
            "run_accession,geo_series,library_layout\n"
            "SRR6,GSE67587,PAIRED\nSRR7,GSE67587,PAIRED\n"
        )
        for mate in (1, 2):
            (self.out / f"SRR6_{mate}.fastq.gz").write_bytes(b"existing")
        with mock.patch.dict(os.environ, {"FAKE_MODE": "always_fail"}), \
                contextlib.redirect_stdout(io.StringIO()) as log:
            code = make_test_data.main(
                ["--sample-sheet", str(sheet), "--out-dir", str(self.out), "--retries", "1"]
            )
        self.assertEqual((code, self.calls()), (1, 1))
        self.assertIn("SRR6: exists, skipped", log.getvalue())
        self.assertIn("SRR7: FAILED:", log.getvalue())

    def test_project_sheet_dry_run_lists_all_runs(self):
        with contextlib.redirect_stdout(io.StringIO()) as log:
            code = make_test_data.main(["--dry-run"])
        self.assertEqual(code, 0)
        self.assertIn("20 run(s)", log.getvalue())

    def test_unknown_run_is_rejected(self):
        with contextlib.redirect_stdout(io.StringIO()) as log:
            code = make_test_data.main(["--dry-run", "--runs", "SRR0000000"])
        self.assertEqual(code, 2)
        self.assertIn("Not in the sample sheet", log.getvalue())


class Handler(http.server.BaseHTTPRequestHandler):
    files: dict[str, bytes] = {}

    def do_GET(self):  # noqa: N802 (http.server API)
        body = self.files.get(self.path)
        if body is None:
            self.send_response(404)
            self.end_headers()
            return
        self.send_response(200)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        with contextlib.suppress(BrokenPipeError, ConnectionResetError):
            self.wfile.write(body)

    def log_message(self, *args):
        pass


class DownloadReferenceTests(unittest.TestCase):
    def setUp(self):
        Handler.files = {}
        self.server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        threading.Thread(target=self.server.serve_forever, daemon=True).start()
        self.addCleanup(self.server.server_close)
        self.addCleanup(self.server.shutdown)
        base = f"http://127.0.0.1:{self.server.server_address[1]}"
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dir = Path(self.tmp.name)
        patcher = mock.patch.object(s3_download_reference, "FLYBASE_GENOMES", base)
        patcher.start()
        self.addCleanup(patcher.stop)
        self.release = s3_download_reference.Release("dsec", "Drosophila_sechellia/dsec_r1.3_X", "r1.3")
        self.fasta_path = "/Drosophila_sechellia/dsec_r1.3_X/fasta/dsec-all-chromosome-r1.3.fasta.gz"
        self.md5_path = "/Drosophila_sechellia/dsec_r1.3_X/fasta/md5sum.txt"

    def test_release_urls_follow_flybase_names(self):
        release = s3_download_reference.RELEASES["dmel"]
        self.assertTrue(release.url("fasta").endswith("dmel_r5.48_FB2012_06/fasta/dmel-all-chromosome-r5.48.fasta.gz"))
        self.assertTrue(release.url("gff").endswith("dmel_r5.48_FB2012_06/gff/dmel-all-no-analysis-r5.48.gff.gz"))

    def test_parse_md5_list(self):
        text = "d41d8cd98f00b204e9800998ecf8427e  ./a.fasta.gz\nnot a line\n0cc175b9c0f1b6a831c399e269772661 *b.gff.gz\n"
        self.assertEqual(
            s3_download_reference.parse_md5_list(text),
            {"a.fasta.gz": "d41d8cd98f00b204e9800998ecf8427e", "b.gff.gz": "0cc175b9c0f1b6a831c399e269772661"},
        )

    def test_download_with_matching_md5(self):
        body = b">chr\nACGT\n"
        Handler.files[self.fasta_path] = body
        Handler.files[self.md5_path] = f"{hashlib.md5(body).hexdigest()}  dsec-all-chromosome-r1.3.fasta.gz\n".encode()
        with contextlib.redirect_stdout(io.StringIO()):
            row = s3_download_reference.fetch_reference_file(self.release, "fasta", self.dir, retries=1)
        self.assertEqual((self.dir / "dsec" / "dsec-all-chromosome-r1.3.fasta.gz").read_bytes(), body)
        self.assertEqual(row["md5_checked"], "yes")
        self.assertEqual(row["file"], "dsec/dsec-all-chromosome-r1.3.fasta.gz")

    def test_md5_mismatch_moves_file_aside(self):
        Handler.files[self.fasta_path] = b">chr\nACGT\n"
        Handler.files[self.md5_path] = b"0" * 32 + b"  dsec-all-chromosome-r1.3.fasta.gz\n"
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(s3_download_reference.DownloadError, "MD5 mismatch"):
            s3_download_reference.fetch_reference_file(self.release, "fasta", self.dir, retries=1)
        self.assertFalse((self.dir / "dsec" / "dsec-all-chromosome-r1.3.fasta.gz").exists())
        self.assertTrue((self.dir / "dsec" / "dsec-all-chromosome-r1.3.fasta.gz.bad").exists())

    def test_missing_md5_list_is_recorded(self):
        Handler.files[self.fasta_path] = b">chr\nACGT\n"
        with contextlib.redirect_stdout(io.StringIO()):
            row = s3_download_reference.fetch_reference_file(self.release, "fasta", self.dir, retries=1)
        self.assertTrue(row["md5_checked"].startswith("no"))

    def test_sources_rows_are_merged_by_file(self):
        path = self.dir / "SOURCES.tsv"
        row = dict.fromkeys(s3_download_reference.SOURCES_FIELDS, "x")
        s3_download_reference.write_sources(path, [{**row, "file": "a", "md5": "old"}, {**row, "file": "b"}])
        s3_download_reference.write_sources(path, [{**row, "file": "a", "md5": "new"}])
        with path.open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([(r["file"], r["md5"]) for r in rows], [("a", "new"), ("b", "x")])


if __name__ == "__main__":
    unittest.main()
