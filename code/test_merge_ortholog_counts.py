import csv
import tempfile
import unittest
from pathlib import Path

from merge_ortholog_counts import MergeError, merge_ortholog_counts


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
                "run_accession,species\nSRR100001,Drosophila melanogaster\n",
            )
            count_table = self.write_file(
                root / "counts.tsv",
                "Geneid\tSRR999999.bam\nFBgn0001\t1\n",
            )
            orthologs = self.write_file(
                root / "orthologs.csv",
                "#gene,Dmel,Dsec,Dsim\nORTH0001,FBgn0001,FBgn1001,FBgn2001\n",
            )

            with self.assertRaisesRegex(MergeError, "absent from the sample sheet"):
                merge_ortholog_counts(
                    {
                        "Dmel": count_table,
                        "Dsec": count_table,
                        "Dsim": count_table,
                    },
                    orthologs,
                    sample_sheet,
                    root / "output.tsv",
                )


if __name__ == "__main__":
    unittest.main()
