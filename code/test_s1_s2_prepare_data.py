import csv
import gzip
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from s1_s2_prepare_data import (
    PreparationError,
    Sample,
    load_samples,
    main,
    process_sample,
)


class LoadSamplesTests(unittest.TestCase):
    def write_sheet(self, directory: str, rows: list[dict[str, str]]) -> Path:
        path = Path(directory) / "samples.csv"
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=["run_accession", "geo_series", "library_layout"],
            )
            writer.writeheader()
            writer.writerows(rows)
        return path

    def test_loads_supported_paired_end_runs(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            sample_sheet = self.write_sheet(
                directory,
                [
                    {
                        "run_accession": "SRR123",
                        "geo_series": "GSE67587",
                        "library_layout": "PAIRED-END",
                    },
                    {
                        "run_accession": "ERR456",
                        "geo_series": "GSE67861",
                        "library_layout": "PE",
                    },
                ],
            )

            self.assertEqual(
                load_samples(sample_sheet),
                [Sample("SRR123", "GSE67587"), Sample("ERR456", "GSE67861")],
            )

    def test_rejects_non_paired_or_duplicate_runs(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            non_paired_sheet = self.write_sheet(
                directory,
                [
                    {
                        "run_accession": "SRR123",
                        "geo_series": "GSE67587",
                        "library_layout": "SINGLE",
                    }
                ],
            )
            with self.assertRaisesRegex(PreparationError, "paired-end"):
                load_samples(non_paired_sheet)

            duplicate_sheet = self.write_sheet(
                directory,
                [
                    {
                        "run_accession": "SRR123",
                        "geo_series": "GSE67587",
                        "library_layout": "PAIRED",
                    },
                    {
                        "run_accession": "SRR123",
                        "geo_series": "GSE67861",
                        "library_layout": "PAIRED",
                    },
                ],
            )
            with self.assertRaisesRegex(PreparationError, "Duplicate"):
                load_samples(duplicate_sheet)


class ProcessSampleTests(unittest.TestCase):
    def test_dry_run_shows_sra_and_fastqc_steps(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            sample_sheet = LoadSamplesTests().write_sheet(
                directory,
                [
                    {
                        "run_accession": "SRR123",
                        "geo_series": "GSE67587",
                        "library_layout": "PAIRED",
                    }
                ],
            )
            output = StringIO()
            with redirect_stdout(output):
                exit_code = main(
                    [
                        "--sample-sheet",
                        str(sample_sheet),
                        "--threads",
                        "2",
                        "--dry-run",
                    ]
                )

            self.assertEqual(exit_code, 0)
            self.assertIn("Would run: prefetch SRR123", output.getvalue())
            self.assertIn("Would run FastQC", output.getvalue())

    def test_dry_run_with_aws_source(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            sample_sheet = LoadSamplesTests().write_sheet(
                directory,
                [{"run_accession": "SRR123", "geo_series": "GSE67587", "library_layout": "PAIRED"}],
            )
            output = StringIO()
            with redirect_stdout(output):
                self.assertEqual(main(["--sample-sheet", str(sample_sheet), "--source", "aws", "--dry-run"]), 0)
            self.assertIn("sra-pub-run-odp.s3.amazonaws.com/sra/SRR123/SRR123", output.getvalue())

    def test_downloads_converts_compresses_and_runs_fastqc(self) -> None:
        sample = Sample("SRR123", "GSE67587")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sra_dir = root / "sra"
            raw_dir = root / "raw"
            work_dir = root / "work"
            qc_dir = root / "qc"

            def mock_run(command: list[str], check: bool, **kwargs) -> None:
                if command[0] == "prefetch":
                    run_dir = Path(command[command.index("-O") + 1])
                    run_dir.mkdir(parents=True, exist_ok=True)
                    (run_dir / "SRR123.sra").write_bytes(b"mock SRA archive")
                elif command[0] == "fasterq-dump":
                    output_dir = Path(command[command.index("--outdir") + 1])
                    for read in (1, 2):
                        (output_dir / f"SRR123_{read}.fastq").write_bytes(
                            b"@read\nACGT\n+\n!!!!\n"
                        )
                elif command[0] == "fastqc":
                    output_dir = Path(command[command.index("--outdir") + 1])
                    for read in (1, 2):
                        (output_dir / f"SRR123_{read}_fastqc.html").write_text(
                            "mock report", encoding="utf-8"
                        )
                else:
                    self.fail(f"Unexpected command: {command[0]}")

            with patch("s1_s2_prepare_data.subprocess.run", side_effect=mock_run) as run, patch(
                "s1_s2_prepare_data.shutil.which", return_value=None
            ):
                with redirect_stdout(StringIO()):
                    process_sample(
                        sample, sra_dir, raw_dir, work_dir, qc_dir, threads=2,
                        source="prefetch",
                    )

            for read in (1, 2):
                fastq = raw_dir / f"SRR123_{read}.fastq.gz"
                with gzip.open(fastq, "rb") as handle:
                    self.assertEqual(handle.read(), b"@read\nACGT\n+\n!!!!\n")
                self.assertTrue(
                    (qc_dir / f"SRR123_{read}_fastqc.html").is_file()
                )
            self.assertEqual(
                [call.args[0][0] for call in run.call_args_list],
                ["prefetch", "fasterq-dump", "fastqc"],
            )
            self.assertIn("--max-size", run.call_args_list[0].args[0])
            self.assertIn("u", run.call_args_list[0].args[0])

            with patch("s1_s2_prepare_data.subprocess.run") as rerun:
                with redirect_stdout(StringIO()):
                    process_sample(
                        sample, sra_dir, raw_dir, work_dir, qc_dir, threads=2
                    )
            rerun.assert_not_called()

    def test_aws_download_and_pigz_compression(self) -> None:
        sample = Sample("SRR123", "GSE67587")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)

            def mock_run(command: list[str], check: bool, **kwargs) -> None:
                if command[0] == "curl":
                    Path(command[command.index("--output") + 1]).write_bytes(b"sra")
                elif command[0] == "fasterq-dump":
                    output_dir = Path(command[command.index("--outdir") + 1])
                    for read in (1, 2):
                        (output_dir / f"SRR123_{read}.fastq").write_bytes(b"@r\nA\n+\n!\n")
                elif command[0] == "/usr/bin/pigz":
                    self.assertIn("4", command)
                    kwargs["stdout"].write(gzip.compress(Path(command[-1]).read_bytes()))
                elif command[0] == "fastqc":
                    output_dir = Path(command[command.index("--outdir") + 1])
                    for read in (1, 2):
                        (output_dir / f"SRR123_{read}_fastqc.html").write_text("x")
                else:
                    self.fail(f"Unexpected command: {command[0]}")

            which = lambda tool: {"curl": "/usr/bin/curl", "pigz": "/usr/bin/pigz"}.get(tool)
            with patch("s1_s2_prepare_data.subprocess.run", side_effect=mock_run) as run, patch(
                "s1_s2_prepare_data.shutil.which", side_effect=which
            ):
                with redirect_stdout(StringIO()):
                    process_sample(sample, root / "sra", root / "raw", root / "work", root / "qc", threads=4,
                                   source="aws")

            self.assertEqual(
                [call.args[0][0] for call in run.call_args_list],
                ["curl", "fasterq-dump", "/usr/bin/pigz", "/usr/bin/pigz", "fastqc"],
            )
            self.assertTrue((root / "sra" / "SRR123" / "SRR123.sra").is_file())
            with gzip.open(root / "raw" / "SRR123_2.fastq.gz", "rb") as handle:
                self.assertEqual(handle.read(), b"@r\nA\n+\n!\n")

    def test_failed_aws_download_falls_back_to_prefetch(self) -> None:
        import subprocess
        from s1_s2_prepare_data import ensure_sra_archive

        with tempfile.TemporaryDirectory() as directory:
            def mock_run(command: list[str], check: bool, **kwargs) -> None:
                if command[0] == "curl":
                    raise subprocess.CalledProcessError(22, command)
                run_dir = Path(command[command.index("-O") + 1])
                (run_dir / "SRR123.sra").write_bytes(b"from prefetch")

            with patch("s1_s2_prepare_data.subprocess.run", side_effect=mock_run) as run, patch(
                "s1_s2_prepare_data.shutil.which", return_value="/usr/bin/curl"
            ):
                with redirect_stdout(StringIO()):
                    archive = ensure_sra_archive(
                        Sample("SRR123", "GSE67587"), Path(directory), source="aws"
                    )
            self.assertEqual(archive.read_bytes(), b"from prefetch")
            self.assertEqual([c.args[0][0] for c in run.call_args_list], ["curl", "prefetch"])

    def test_moves_a_nested_prefetch_archive_up(self) -> None:
        from s1_s2_prepare_data import ensure_sra_archive

        with tempfile.TemporaryDirectory() as directory:
            def mock_run(command: list[str], check: bool, **kwargs) -> None:
                nested = Path(command[command.index("-O") + 1]) / "SRR123"
                nested.mkdir(parents=True)
                (nested / "SRR123.sra").write_bytes(b"nested archive")
                (nested / "SRR123.sra.prf").write_bytes(b"")

            with patch("s1_s2_prepare_data.subprocess.run", side_effect=mock_run):
                with redirect_stdout(StringIO()):
                    archive = ensure_sra_archive(Sample("SRR123", "GSE67587"), Path(directory))
            self.assertEqual(archive, Path(directory) / "SRR123" / "SRR123.sra")
            self.assertEqual(archive.read_bytes(), b"nested archive")
            self.assertFalse((Path(directory) / "SRR123" / "SRR123").exists())

    def test_work_dir_option_is_passed_to_fasterq_dump(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample_sheet = LoadSamplesTests().write_sheet(
                directory,
                [{"run_accession": "SRR123", "geo_series": "GSE67587", "library_layout": "PAIRED"}],
            )
            seen: list[str] = []

            def fake_process(sample, sra_dir, raw_dir, work_dir, qc_dir, threads, source):
                seen.append(str(work_dir))

            with patch("s1_s2_prepare_data.process_sample", side_effect=fake_process), patch(
                "s1_s2_prepare_data.available_tools", return_value=[]
            ):
                with redirect_stdout(StringIO()):
                    code = main(["--sample-sheet", str(sample_sheet), "--work-dir", str(root / "scratch")])
            self.assertEqual(code, 0)
            self.assertEqual(seen, [str((root / "scratch").resolve())])

    def test_rejects_a_partial_existing_pair(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            raw_dir = Path(directory)
            (raw_dir / "SRR123_1.fastq.gz").write_bytes(b"partial")

            with self.assertRaisesRegex(PreparationError, "Incomplete FASTQ pair"):
                process_sample(
                    Sample("SRR123", "GSE67587"),
                    Path(directory) / "sra",
                    raw_dir,
                    Path(directory) / "work",
                    Path(directory) / "qc",
                    threads=1,
                )

if __name__ == "__main__":
    unittest.main()
