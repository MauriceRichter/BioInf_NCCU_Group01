"""Tests for reference preparation, Step 4 alignment and Step 5 counting.

The alignment tests use small fake hisat2, samtools and featureCounts scripts,
so they run in seconds and need neither the real tools nor real data.
"""

from __future__ import annotations

import contextlib
import io
import os
import stat
import tempfile
import textwrap
import unittest
from pathlib import Path

import s4_align
import s5_count
from alignment_inputs import PipelineError, load_runs
import s3_prepare_reference as pr

PROJECT_SHEET = Path(__file__).resolve().parents[1] / "data" / "metadata" / "sample_sheet_template.csv"

GFF = textwrap.dedent("""\
    ##gff-version 3
    chr1\tFlyBase\tgene\t1\t500\t.\t+\t.\tID=FBgn0000001;Name=g1
    chr1\tFlyBase\texon\t1\t100\t.\t+\t.\tParent=FBtr0000001;parent_type=mRNA
    chr1\tFlyBase\tmRNA\t1\t100\t.\t+\t.\tID=FBtr0000001;Parent=FBgn0000001
    chr1\tFlyBase\tmRNA\t1\t500\t.\t+\t.\tID=FBtr0000002;Parent=FBgn0000001
    chr1\tFlyBase\texon\t400\t500\t.\t+\t.\tParent=FBtr0000001,FBtr0000002
    chr2\tFlyBase\ttRNA\t1\t70\t.\t-\t.\tID=FBtr0000003;Parent=FBgn0000002
    chr2\tFlyBase\texon\t1\t70\t.\t-\t.\tParent=FBtr0000003
    chr2\tFlyBase\texon\t80\t90\t.\t-\t.\tParent=FBtr9999999
    chr2\tFlyBase\tCDS\t1\t70\t.\t-\t0\tParent=FBtr0000003
    ##FASTA
    >chr1
    ACGT
    """)


class ConvertGffTests(unittest.TestCase):
    def convert(self, text: str) -> tuple[str, pr.ConversionResult]:
        out = io.StringIO()
        result = pr.convert_gff_to_gtf(io.StringIO(text), out)
        return out.getvalue(), result

    def test_exon_before_its_transcript_still_gets_gene_id(self):
        gtf, _ = self.convert(GFF)
        first = gtf.splitlines()[0]
        self.assertIn('gene_id "FBgn0000001"; transcript_id "FBtr0000001";', first)

    def test_shared_exon_written_once_per_transcript(self):
        gtf, result = self.convert(GFF)
        shared = [line for line in gtf.splitlines() if "\t400\t500\t" in line]
        self.assertEqual(len(shared), 2)
        self.assertEqual(result.genes, {"FBgn0000001", "FBgn0000002"})
        self.assertEqual(result.transcript_types["mRNA"], 2)
        self.assertEqual(result.transcript_types["tRNA"], 1)

    def test_only_exons_written_and_unknown_parent_counted(self):
        gtf, result = self.convert(GFF)
        self.assertTrue(all(line.split("\t")[2] == "exon" for line in gtf.splitlines()))
        self.assertEqual(result.exon_lines, 4)
        self.assertEqual(result.skipped_exons, 1)
        self.assertEqual(result.seqids, {"chr1", "chr2"})

    def test_embedded_fasta_is_not_parsed(self):
        text = GFF + "chr3\tFlyBase\texon\t1\t2\t.\t+\t.\tParent=FBtr0000001\n"
        _, result = self.convert(text)
        self.assertNotIn("chr3", result.seqids)


class SampleSheetTests(unittest.TestCase):
    def test_project_sheet_maps_every_species(self):
        runs = load_runs(PROJECT_SHEET)
        self.assertEqual(len(runs), 20)
        counts = {code: sum(run.species == code for run in runs) for code in ("dmel", "dsec", "dsim")}
        self.assertEqual(counts, {"dmel": 2, "dsec": 12, "dsim": 6})

    def test_filter_and_unknown_run(self):
        runs = load_runs(PROJECT_SHEET, ["SRR5638358", "SRR1952772"])
        self.assertEqual([run.accession for run in runs], ["SRR1952772", "SRR5638358"])
        with self.assertRaises(PipelineError):
            load_runs(PROJECT_SHEET, ["SRR0000000"])


class ParsingTests(unittest.TestCase):
    def test_hisat2_new_summary(self):
        text = "HISAT2 summary stats:\n\tTotal pairs: 100000\n\tOverall alignment rate: 92.35%\n"
        self.assertEqual(s4_align.parse_hisat2_summary(text),
                         {"read_pairs": "100000", "overall_alignment_rate": "92.35"})
        with self.assertRaises(PipelineError):
            s4_align.parse_hisat2_summary("42 reads; of these:")

    def test_featurecounts_assigned_sums_columns(self):
        text = "Status\ta.bam\tb.bam\nAssigned\t10\t5\nUnassigned_NoFeatures\t3\t3\n"
        self.assertEqual(s5_count.parse_featurecounts_assigned(text), 15)

    def test_strand_verdict(self):
        self.assertIn("unstranded", s5_count.strand_verdict(1000, 510, 490)[1])
        self.assertIn("--strandedness 1", s5_count.strand_verdict(1000, 980, 20)[1])
        self.assertIn("--strandedness 2", s5_count.strand_verdict(1000, 20, 980)[1])
        self.assertIn("unclear", s5_count.strand_verdict(1000, 750, 250)[1])
        self.assertIn("unclear", s5_count.strand_verdict(0, 0, 0)[1])


FAKE_HISAT2 = """\
import sys
args = sys.argv[1:]
summary = args[args.index("--summary-file") + 1]
open(summary, "w").write("HISAT2 summary stats:\\n\\tTotal pairs: 7\\n\\tOverall alignment rate: 85.71%\\n")
sys.stdout.write("@HD\\tVN:1.0\\n")
"""

FAKE_SAMTOOLS = """\
import sys
args = sys.argv[1:]
if args[0] == "sort":
    data = sys.stdin.read()
    open(args[args.index("-o") + 1], "w").write("BAM:" + data)
elif args[0] == "quickcheck":
    sys.exit(0 if open(args[1]).read().startswith("BAM:") else 1)
"""

FAKE_FEATURECOUNTS = """\
import os, sys
args = sys.argv[1:]
out = args[args.index("-o") + 1]
strand = int(args[args.index("-s") + 1])
bams = args[args.index(out) + 1:]
assigned = {0: 100, 1: 49, 2: 51}[strand]
with open(out, "w") as handle:
    handle.write("# Program:featureCounts\\n")
    handle.write("\\t".join(["Geneid", "Chr", "Start", "End", "Strand", "Length", *bams]) + "\\n")
    handle.write("\\t".join(["FBgn0000001", "chr1", "1", "100", "+", "100", *["4"] * len(bams)]) + "\\n")
with open(out + ".summary", "w") as handle:
    handle.write("\\t".join(["Status", *bams]) + "\\n")
    handle.write("\\t".join(["Assigned", str(assigned), *["0"] * (len(bams) - 1)]) + "\\n")
"""


class PipelineWithFakeToolsTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        root = Path(self.tmp.name)
        self.bin = root / "bin"
        self.bin.mkdir()
        for name, body in (("hisat2", FAKE_HISAT2), ("samtools", FAKE_SAMTOOLS),
                           ("featureCounts", FAKE_FEATURECOUNTS)):
            path = self.bin / name
            path.write_text(f"#!{os.sys.executable}\n{body}")
            path.chmod(path.stat().st_mode | stat.S_IEXEC)
        self.old_path = os.environ["PATH"]
        os.environ["PATH"] = f"{self.bin}{os.pathsep}{self.old_path}"

        self.raw = root / "raw"
        self.raw.mkdir()
        self.ref = root / "reference"
        for species in ("dsec", "dsim"):
            (self.ref / species / "hisat2").mkdir(parents=True)
            (self.ref / species / "hisat2" / ".complete").write_text("ok\n")
            (self.ref / species / f"{species}.gtf").write_text("")
        self.out = root / "out"
        self.runs = ["SRR1952772", "SRR1952773", "SRR1973492"]
        for run in self.runs:
            for mate in (1, 2):
                (self.raw / f"{run}_{mate}.fastq.gz").write_text("")

    def tearDown(self):
        os.environ["PATH"] = self.old_path
        self.tmp.cleanup()

    def run_step(self, entry_point, *extra: str) -> tuple[int, str]:
        args = ["--sample-sheet", str(PROJECT_SHEET),
                "--reference-dir", str(self.ref), "--out-dir", str(self.out),
                "--runs", *self.runs, *extra]
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(buffer):
            code = entry_point(args)
        return code, buffer.getvalue()

    def test_align_then_strand_test_then_count(self):
        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw))
        self.assertEqual(code, 0, output)
        code, output = self.run_step(s5_count.main, "--strand-test")
        self.assertEqual(code, 0, output)
        for run in self.runs:
            self.assertTrue((self.out / "bam" / f"{run}.bam").exists())
            self.assertFalse((self.out / "bam" / f"{run}.bam.partial").exists())
        summary = (self.out / "qc" / "alignment_summary.tsv").read_text().splitlines()
        self.assertEqual(len(summary), 4)
        self.assertIn("SRR1952772\tdsec\tDsec_TW_M\t7\t85.71", summary[1])
        strand = (self.out / "qc" / "strandedness.tsv").read_text()
        self.assertIn("unstranded", strand)

        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw))
        self.assertEqual(code, 0, output)
        self.assertIn("3 already aligned, 0 to align", output)
        code, output = self.run_step(s5_count.main, "--strandedness", "0")
        self.assertEqual(code, 0, output)
        dsec = (self.out / "counts" / "dsec_counts.tsv").read_text().splitlines()
        self.assertEqual(dsec[0], "gene_id\tlength\tSRR1952772\tSRR1952773")
        self.assertEqual(dsec[1], "FBgn0000001\t100\t4\t4")
        dsim = (self.out / "counts" / "dsim_counts.tsv").read_text().splitlines()
        self.assertEqual(dsim[0], "gene_id\tlength\tSRR1973492")

    def test_standalone_steps_share_only_the_bams(self):
        args = ["--reference-dir", str(self.ref), "--out-dir", str(self.out),
                "--runs", *self.runs]
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(s4_align.main([*args, "--raw-dir", str(self.raw)]), 0)
            self.assertFalse((self.out / "counts").exists())
            self.raw.rename(self.raw.with_name("unused_fastqs"))
            self.assertEqual(s5_count.main([*args, "--strandedness", "0"]), 0)
        self.assertTrue((self.out / "counts" / "dsec_counts.tsv").exists())

    def test_missing_fastq_and_missing_index_are_reported(self):
        (self.raw / "SRR1952772_2.fastq.gz").unlink()
        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw))
        self.assertEqual(code, 1)
        self.assertIn("FASTQ file(s) missing", output)

        (self.raw / "SRR1952772_2.fastq.gz").write_text("")
        (self.ref / "dsim" / "hisat2" / ".complete").unlink()
        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw))
        self.assertEqual(code, 1)
        self.assertIn("No HISAT2 index for dsim", output)

    def test_failed_quickcheck_leaves_no_bam(self):
        (self.bin / "samtools").write_text(
            f"#!{os.sys.executable}\nimport sys\n"
            "args = sys.argv[1:]\n"
            "if args[0] == 'sort':\n"
            "    sys.stdin.read(); open(args[args.index('-o') + 1], 'w').write('broken')\n"
            "else:\n    sys.exit(1)\n"
        )
        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw))
        self.assertEqual(code, 1)
        self.assertIn("quickcheck failed", output)
        self.assertFalse(any((self.out / "bam").glob("*.bam")))
        self.assertFalse(any((self.out / "bam").glob("*.partial")))

    def test_dry_run_runs_nothing(self):
        code, output = self.run_step(s4_align.main, "--raw-dir", str(self.raw), "--dry-run")
        self.assertEqual(code, 0, output)
        self.assertIn("align SRR1973492 (dsim, Dsim_JP_M)", output)
        self.assertFalse((self.out / "bam").exists())


if __name__ == "__main__":
    unittest.main()
