import csv
import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path

MODULE_PATH = Path(__file__).with_name("s6_merge_orthologs.py")
SPEC = importlib.util.spec_from_file_location("merge_orthologs", MODULE_PATH)
if SPEC is None or SPEC.loader is None:
    raise RuntimeError(f"Cannot load merger module from {MODULE_PATH}")
MERGER = importlib.util.module_from_spec(SPEC)
sys.modules[SPEC.name] = MERGER
SPEC.loader.exec_module(MERGER)

MergeError = MERGER.MergeError
load_count_table = MERGER.load_count_table
merge_ortholog_counts = MERGER.merge_ortholog_counts


class MergeOrthologCountsTests(unittest.TestCase):
    def write_file(self, path: Path, content: str) -> Path:
        path.write_text(content, encoding="utf-8")
        return path

    def test_merges_featurecounts_tables_and_reports_unmatched_orthologs(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample_sheet = self.write_file(
                root / "samples.csv",
                "run_accession,species\n"
                "SRR100001,Drosophila melanogaster\n"
                "SRR100002,Drosophila sechellia\n"
                "SRR100003,Drosophila simulans\n",
            )
            featurecounts_header = (
                "Geneid\tChr\tStart\tEnd\tStrand\tLength\t"
            )
            dmel_counts = self.write_file(
                root / "Dmel.tsv",
                featurecounts_header + "/data/SRR100001.bam\n"
                "FBgn0001\t2L\t1\t10\t+\t10\t5\n"
                "FBgn0002\t2L\t11\t20\t+\t10\t0\n",
            )
            dsec_counts = self.write_file(
                root / "Dsec.tsv",
                featurecounts_header + "/data/SRR100002.bam\n"
                "FBgn1001\t2L\t1\t10\t+\t10\t7\n"
                "FBgn1002\t2L\t11\t20\t+\t10\t0\n",
            )
            dsim_counts = self.write_file(
                root / "Dsim.tsv",
                featurecounts_header + "/data/SRR100003.bam\n"
                "FBgn2001\t2L\t1\t10\t+\t10\t9\n",
            )
            orthologs = self.write_file(
                root / "orthologs.csv",
                "#gene,Dmel,Dsec,Dsim\n"
                "ORTH0001,FBgn0001,FBgn1001,FBgn2001\n"
                "ORTH0002,FBgn0002,FBgn1002,FBgn2002\n",
            )
            output = root / "results" / "ortholog_counts.tsv"

            merged, excluded, excluded_path = merge_ortholog_counts(
                {"Dmel": dmel_counts, "Dsec": dsec_counts, "Dsim": dsim_counts},
                orthologs,
                sample_sheet,
                output,
            )

            self.assertEqual((merged, excluded), (1, 1))
            with output.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(
                rows,
                [
                    ["ortholog_id", "SRR100001", "SRR100002", "SRR100003"],
                    ["ORTH0001", "5", "7", "9"],
                ],
            )
            with excluded_path.open(encoding="utf-8", newline="") as handle:
                excluded_rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(
                excluded_rows,
                [
                    ["ortholog_id", "reason"],
                    ["ORTH0002", "Dsim:gene_id_not_found_in_counts"],
                ],
            )

    def test_rejects_count_columns_not_represented_in_sample_sheet(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample_sheet = self.write_file(
                root / "samples.csv",
                "run_accession,species\n"
                "SRR100001,Drosophila melanogaster\n"
                "SRR100002,Drosophila sechellia\n"
                "SRR100003,Drosophila simulans\n",
            )
            dmel_counts = self.write_file(
                root / "Dmel_counts.tsv",
                "Geneid\tSRR999999.bam\nFBgn0001\t1\n",
            )
            dsec_counts = self.write_file(
                root / "Dsec_counts.tsv",
                "Geneid\tSRR100002.bam\nFBgn1001\t1\n",
            )
            dsim_counts = self.write_file(
                root / "Dsim_counts.tsv",
                "Geneid\tSRR100003.bam\nFBgn2001\t1\n",
            )
            orthologs = self.write_file(
                root / "orthologs.csv",
                "#gene,Dmel,Dsec,Dsim\nORTH0001,FBgn0001,FBgn1001,FBgn2001\n",
            )

            with self.assertRaisesRegex(MergeError, "absent from the sample sheet"):
                merge_ortholog_counts(
                    {
                        "Dmel": dmel_counts,
                        "Dsec": dsec_counts,
                        "Dsim": dsim_counts,
                    },
                    orthologs,
                    sample_sheet,
                    root / "output.tsv",
                )

    def test_merges_project_scope_when_dmel_count_table_is_omitted(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample_sheet = self.write_file(
                root / "samples.csv",
                "run_accession,species\n"
                "SRR100001,Drosophila melanogaster\n"
                "SRR100002,Drosophila sechellia\n"
                "SRR100003,Drosophila simulans\n",
            )
            dsec_counts = self.write_file(
                root / "Dsec_counts.tsv",
                "gene_id\tlength\tSRR100002\nFBgn1001\t420\t7\n",
            )
            dsim_counts = self.write_file(
                root / "Dsim_counts.tsv",
                "gene_id\tlength\tSRR100003\nFBgn2001\t390\t9\n",
            )
            orthologs = self.write_file(
                root / "orthologs.csv",
                "#gene,Dmel,Dsec,Dsim\nORTH0001,,FBgn1001,FBgn2001\n",
            )
            output = root / "ortholog_counts.tsv"

            merged, excluded, _ = merge_ortholog_counts(
                {"Dsec": dsec_counts, "Dsim": dsim_counts},
                orthologs,
                sample_sheet,
                output,
            )

            self.assertEqual((merged, excluded), (1, 0))
            with output.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(
                rows,
                [
                    ["ortholog_id", "SRR100002", "SRR100003"],
                    ["ORTH0001", "7", "9"],
                ],
            )

    def test_reads_step_5_matrix_with_gene_length_column(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            sample_sheet = self.write_file(
                root / "samples.csv",
                "run_accession,species\nSRR100001,Drosophila sechellia\n",
            )
            count_table = self.write_file(
                root / "Dsec_counts.tsv",
                "gene_id\tlength\tSRR100001\nFBgn1001\t420\t12\n",
            )

            counts = load_count_table(
                count_table, "Dsec", MERGER.load_samples(sample_sheet)
            )

            self.assertEqual(counts, {"FBgn1001": {"SRR100001": 12}})


if __name__ == "__main__":
    unittest.main()
