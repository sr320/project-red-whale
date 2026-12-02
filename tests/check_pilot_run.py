#!/usr/bin/env python3
"""Check a real pilot run on the fixtures (make real-run; CI).

    python3 tests/check_pilot_run.py results/test/TEST2026_FIXTURE_WGBS/pilot/TEST

The test profile pilots S1, a directional library, and S3, the same reads
listed read 2 first. The pilot must call S1 directional and S3 swapped, and
must have read an M-bias table for each.
"""
import csv
import json
import sys
from pathlib import Path

d = Path(sys.argv[1])
pilot = json.loads((d / "pilot.json").read_text())
kinds = {sid: s["library_type"] for sid, s in pilot["samples"].items()}
print(json.dumps(pilot["suggestion"], indent=2))
for sid, s in pilot["samples"].items():
    print(sid, s["library_type"], "; ".join(s["evidence"]))
assert kinds == {"S1": "directional", "S3": "complementary"}, kinds
s = pilot["suggestion"]
assert s["library_type"] == "directional" and s["bismark_mode_args"] == "" and s["swap_mates"] == ["S3"], s
with (d / "pilot.tsv").open() as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))
assert len(rows) == 6, len(rows)
rate = {(r["sample_id"], r["mode"]): float(r["mapping_pct"]) for r in rows}
assert rate[("S1", "directional")] > 50 and rate[("S1", "pbat")] < 5, rate
assert rate[("S3", "pbat")] > 50 and rate[("S3", "directional")] < 5, rate
with (d / "pilot_mbias.tsv").open() as fh:
    mbias = list(csv.DictReader(fh, delimiter="\t"))
assert {r["sample_id"] for r in mbias} == {"S1", "S3"}, "no M-bias rows for a pilot library"
assert {r["read"] for r in mbias} == {"1", "2"}
print("pilot run OK")
