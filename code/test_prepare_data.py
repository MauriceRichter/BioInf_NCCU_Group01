import csv
import gzip
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from prepare_data import PreparationError, Sample, load_samples, main, process_sample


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

    def test_downloads_converts_compresses_and_runs_fastqc(self) -> None:
        sample = Sample("SRR123", "GSE67587")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sra_dir = root / "sra"
            raw_dir = root / "raw"
            work_dir = root / "work"
            qc_dir = root / "qc"

            def mock_run(command: list[str], check: bool) -> None:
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

            with patch("prepare_data.subprocess.run", side_effect=mock_run) as run:
                with redirect_stdout(StringIO()):
                    process_sample(
                        sample, sra_dir, raw_dir, work_dir, qc_dir, threads=2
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

            with patch("prepare_data.subprocess.run") as rerun:
                with redirect_stdout(StringIO()):
                    process_sample(
                        sample, sra_dir, raw_dir, work_dir, qc_dir, threads=2
                    )
            rerun.assert_not_called()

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
