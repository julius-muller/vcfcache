"""Offline regression checks: python -m unittest -v test_review."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pysam
from review import compare, stages

HEAD = """##fileformat=VCFv4.2
##contig=<ID=22,length=200>
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Gene|Consequence|Score">
##INFO=<ID=DP,Number=1,Type=Integer,Description="depth">
##INFO=<ID=END,Number=1,Type=Integer,Description="end">
##INFO=<ID=X,Number=.,Type=Float,Description="values">
##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">
##FORMAT=<ID=Y,Number=.,Type=Float,Description="values">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tONE\tTWO
"""
A = "A|intron_variant&non_coding_transcript_variant|4"
B = "B|missense_variant|6"


def record(entries, reverse=False):
    items = ["DP=1", "CSQ=" + ",".join(entries)]
    if reverse:
        items.reverse()
    return "22\t2\t.\tC\tG\t.\tPASS\t" + ";".join(items) + "\tGT\t1|0\t1/1\n"


def numeric_row(entries):
    return (
        record(entries)
        .replace("G\t.\tPASS", "<DEL>\tnan\tPASS")
        .replace("DP=1", "DP=1;END=30;X=nan,1.0000001")
        .replace("GT\t1|0\t1/1", "GT:Y\t1|0:nan,1.0000001\t1/1:.,nan")
    )


class Review(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.left = self.root / "a.vcf"
        self.right = self.root / "b.vcf"
        self.left.write_text(HEAD + record([A, B, A]))

    def test_review_saved_pair_without_local_configuration(self):
        self.right.write_text(HEAD + record([B, A, A]))
        for arm, source in [("direct", self.left), ("cached", self.right)]:
            with (
                pysam.VariantFile(source) as src,
                pysam.VariantFile(
                    self.root / f"{arm}.bcf", "wb", header=src.header
                ) as dst,
            ):
                dst.write(next(src))
        old = {"records": 1, "samples": 2, "hits": 1, "different_rendered_records": 1}
        (self.root / "result.json").write_text(json.dumps(old))
        script = Path(__file__).resolve().with_name("benchmark.py")
        cmd = [sys.executable, script, "review", ".", "review22"]
        result = subprocess.run(cmd, cwd=self.root, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        output = self.root / "review22" / "review.json"
        report = json.loads(output.read_text())
        self.assertEqual(report["original_difference_count"], 1)
        self.assertEqual(report["order_only"], 1)
        self.assertEqual(report["unexplained"], 0)
        repeat = subprocess.run(cmd, cwd=self.root, capture_output=True, text=True)
        self.assertNotEqual(repeat.returncode, 0)
        self.assertIn("ERROR:", repeat.stderr)
        self.assertEqual(json.loads(output.read_text()), report)
        self.assertEqual(json.loads((self.root / "result.json").read_text()), old)

    def test_orders(self):
        for entries, rev, label in [
            ([A, B, A], False, "identical"),
            ([A, A, B], False, "csq_order_only"),
            ([A, B, A], True, "info_order_only"),
            ([B, A, A], True, "both_orders_only"),
        ]:
            self.right.write_text(HEAD + record(entries, rev))
            report = compare(self.left, self.right)
            self.assertEqual(report["categories"], {label: 1})
            self.assertEqual(report["unexplained"], 0)

    def test_matched_nan_with_symbolic_end_and_csq_reordering(self):
        row = numeric_row([A, B])
        self.left.write_text(HEAD + row + row)
        self.right.write_text(HEAD + row + numeric_row([B, A]))
        report = compare(self.left, self.right)
        self.assertEqual(report["categories"], {"identical": 1, "csq_order_only": 1})
        self.assertEqual(
            report["matched_nan_fields"], {"INFO": 2, "FORMAT": 2, "QUAL": 2}
        )
        self.assertEqual(report["matched_nan_records"], 2)
        self.assertEqual(report["different_rendered_records"], 1)
        self.assertEqual(report["unexplained"], 0)

    def test_nan_does_not_hide_changes(self):
        row = numeric_row([A, B])
        self.left.write_text(HEAD + row)
        for bad in (
            row.replace("END=30", "END=31"),
            row.replace("X=nan", "X=."),
            row.replace("X=nan", "X=0"),
            row.replace(".,nan", "nan,."),
            row.replace("\tnan\t", "\t.\t"),
            row.replace("1|0", "0|1"),
        ):
            self.right.write_text(HEAD + bad)
            self.assertEqual(compare(self.left, self.right)["unexplained"], 1)

    def test_distinct_floats_rendered_identically_still_fail(self):
        row = numeric_row([A, B]).replace("\tnan\t", "\t1.0000001\t")
        self.left.write_text(HEAD + row)
        for field, part in (
            ("QUAL", "\t1.0000001\t"),
            ("INFO", "X=nan,1.0000001"),
            ("FORMAT", "1|0:nan,1.0000001"),
        ):
            bad = row.replace(part, part.replace("1.0000001", "1.0000002"))
            self.right.write_text(HEAD + bad)
            report = compare(self.left, self.right)
            self.assertEqual(report["different_rendered_records"], 0)
            self.assertEqual(report["decoded_only_differences"], 1)
            self.assertEqual(report["decoded_difference_fields"], {field: 1})
            self.assertEqual(report["unexplained"], 1)

    def test_real_differences(self):
        row = record([A, B, A])
        for bad in (
            record([A, B]),
            record([A, B, B]),
            row.replace("DP=1", "DP=2"),
            row.replace("1|0", "1/0"),
            row.replace("missense_variant|6", "missense_variant|2"),
            row.replace("C\tG", "C\tA"),
            record([A.replace("A|", "B|"), B.replace("B|", "A|"), A]),
        ):
            self.right.write_text(HEAD + bad)
            self.assertEqual(compare(self.left, self.right)["unexplained"], 1)

    def test_invalid_pairs(self):
        for bad in (
            HEAD,
            HEAD.replace("ONE", "OTHER") + record([A, B, A]),
            HEAD.replace("Gene|Consequence", "Consequence|Gene") + record([A, B, A]),
        ):
            self.right.write_text(bad)
            with self.assertRaises(ValueError):
                compare(self.left, self.right)

    def test_logs(self):
        self.assertIsNone(stages(self.root, "direct"))
        (self.root / "cached.log").write_text(
            "[23:59:51] Step 1/4: overlay\n[23:59:58] Step 2/4: select\n"
            "[23:59:59] Step 3/4: Annotating 9 (started early)\n"
            "[00:04:59] Recipe finished 308.000s after its early start, exit status 0\n"
            "[00:04:59] Step 4/4: Overlay\n[00:05:01] Workflow completed successfully in 310.0s\n"
        )
        times = stages(self.root, "cached")
        self.assertEqual(times["overlay_interval_s"], 7)
        self.assertEqual(times["wait_for_recipe_s"], 300)
        self.assertEqual(times["recipe_including_stream_wait_s"], 308)
        self.assertEqual(times["merge_to_end_s"], 2)
