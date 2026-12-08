"""Check the canonical snapshot, deliberate reference-only rows and compiled liver sample set."""
import csv
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HELPERS = ROOT / "six_cancer_pipeline/core_helpers"
SOURCE = ROOT.parents[1] / "supplementary_data"
PROJECT = next((p for p in ROOT.parents if (p / "SP2_PanMouse_HumanSubtype/tool/geo_labels.py").is_file()), None)


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


class LabelConsistencyTest(unittest.TestCase):
    @unittest.skipUnless(PROJECT, "requires the full project")
    def test_canonical_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            fresh = Path(tmp) / "canonical.csv"
            subprocess.run([sys.executable, "-B", str(HELPERS / "export_hcc_labels.py"),
                            str(PROJECT), "--out", str(fresh)], check=True)
            self.assertEqual(rows(fresh), rows(HELPERS / "hcc_labels/canonical.csv"))

    @unittest.skipUnless(shutil.which("Rscript") and SOURCE.is_dir(), "requires R and the source tables")
    def test_reference_pool_and_audit(self):
        with tempfile.TemporaryDirectory() as tmp:
            exported = Path(tmp) / "read.csv"
            expr = ("library(data.table); a <- commandArgs(TRUE); source(a[1]); "
                    "fwrite(read_hcc_labels(NULL), a[2], na = '')")
            subprocess.run(["Rscript", "--vanilla", "-e", expr, str(HELPERS / "read_expression.R"), str(exported)],
                           env={**os.environ, "LANG": "en_US.UTF-8"}, check=True, capture_output=True)
            labelled = {r["sample"]: r for r in rows(exported)}
        pool = {r["sample"] for r in rows(SOURCE / "Supplementary_Data_6f_LiverReference_SampleScores.csv") if r["in_compiled_control"] == "TRUE"}
        self.assertEqual({s for s, r in labelled.items() if r["type"] == "Normal"}, pool)
        extras = rows(HELPERS / "hcc_labels/reference_livers.csv")
        self.assertEqual(len(extras), 3)
        self.assertTrue(all(r["type"] == "Normal" and r["geo_accession"] == "GSE229764" for r in extras))
        for row in rows(HELPERS / "hcc_labels/label_history.csv"):
            current = labelled[row["sample"]]
            self.assertEqual(current["GSM"], row["GSM"])
            self.assertEqual(current[row["field"]] or "None", row["value_used"])

