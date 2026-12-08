"""The release reads label snapshots, and its exporter delegates to the project's GEO reader."""
import ast
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HELPERS = ROOT / "six_cancer_pipeline/core_helpers"


class LabelReaderTest(unittest.TestCase):
    def test_no_shared_workbook_reader_in_release(self):
        workbook = "sampleinfo" + ".xlsx"
        for path in list(ROOT.rglob("*.R")) + list(ROOT.rglob("*.py")):
            if path == Path(__file__).resolve():
                continue
            code = "\n".join(line.split("#", 1)[0] for line in path.read_text().splitlines())
            self.assertNotIn(workbook, code, path)
        tree = ast.parse((HELPERS / "export_hcc_labels.py").read_text())
        self.assertTrue(any(isinstance(n, ast.ImportFrom) and n.module == "geo_labels"
                            and any(item.name == "load_sampleinfo" for item in n.names) for n in ast.walk(tree)))

    def test_analysis_reader_uses_the_two_release_inputs(self):
        body = (HELPERS / "read_expression.R").read_text().split("read_hcc_labels <- function(project) {", 1)[1].split("\n}", 1)[0]
        self.assertIn("canonical.csv", body)
        self.assertIn("reference_livers.csv", body)
        self.assertNotRegex(body, re.compile(r"read[._]xlsx|read[._]excel", re.I))

