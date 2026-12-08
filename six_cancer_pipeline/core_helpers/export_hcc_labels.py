#!/usr/bin/env python3
"""Export this release's HCC analysis columns via the project's canonical GEO reader."""
import argparse
import csv
import sys
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument("project", type=Path)
parser.add_argument("--out", type=Path, default=Path(__file__).resolve().parent / "hcc_labels" / "canonical.csv")
args = parser.parse_args()
sys.dont_write_bytecode = True
sys.path.insert(0, str(args.project.resolve() / "SP2_PanMouse_HumanSubtype" / "tool"))
from geo_labels import load_sampleinfo

fields = ["sample", "GSM", "geo_accession", "age", "strain", "condition", "type", "GENOMTYPE", "label", "Diet", "Toxin", "Model"]
frame = load_sampleinfo(args.project, verbose=False)[fields]
manifest = Path(__file__).resolve().parents[4] / "geo_inhouse/InHouse_Mouse_Analysis_Manifest.csv"
with manifest.open(newline="") as handle:
    inhouse = [row["sample"] for row in csv.DictReader(handle)]
if len(inhouse) != len(set(inhouse)):
    raise ValueError("Duplicate samples in the analysis manifest")
own = frame["geo_accession"].str.strip().eq("This study")
if not set(inhouse).issubset(set(frame.loc[own, "sample"])):
    raise ValueError("Analysis samples missing from the canonical GEO reader")
frame = frame.loc[~own | frame["sample"].isin(inhouse)]
if frame["sample"].isna().any() or frame["sample"].duplicated().any():
    raise ValueError("Missing or duplicate sample identifiers in the canonical export")
args.out.parent.mkdir(parents=True, exist_ok=True)
frame.to_csv(args.out, index=False, quoting=csv.QUOTE_MINIMAL)

