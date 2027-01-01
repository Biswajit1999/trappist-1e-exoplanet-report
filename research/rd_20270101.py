#!/usr/bin/env python3
"""Visit-level depth shifts versus pipeline spread

For each visit, compare the median pipeline depth with the first three visit medians and express the shift relative to that visit’s full pipeline range.
Boundary: The range is descriptive, not an uncertainty; stellar contamination and correlated reductions prohibit a detection inference.

Run from any directory: python research/rd_20270101.py
Prints JSON; requires only the Python standard library.
"""
import csv
import hashlib
import io
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = "figures/analysis_summary.json"
EXPECTED_GIT_BLOB = "a2b05d26ab78e7a7cfd57d16a24f91ed0679651a"
payload = (ROOT / SOURCE).read_bytes()
blob = hashlib.sha1(f"blob {len(payload)}\0".encode() + payload).hexdigest()
if blob != EXPECTED_GIT_BLOB:
    raise SystemExit(f"Input revision mismatch: {blob} != {EXPECTED_GIT_BLOB}")
raw = payload.decode("utf-8-sig")

def read_csv():
    return list(csv.DictReader(io.StringIO(raw)))

def read_json():
    return json.loads(raw)

j=read_json()
v=j["visit_summary"]
ref=statistics.median(r["median_weighted_mean_depth_ppm"] for r in v[:3])
out=[]
for r in v:
    d=r["median_weighted_mean_depth_ppm"]-ref
    w=r["pipeline_range_ppm"]
    out.append([r["visit"],round(d,2),round(w,2),round(d/w,2) if w else None])
headline=f"The largest absolute visit shift from the first-three-visit median is {max(abs(r[1]) for r in out):.2f} ppm."

columns = ["Visit","Shift (ppm)","Pipeline range (ppm)","Shift/range"]
assert out and all(len(r) == len(columns) for r in out)
result = {
    "input": SOURCE,
    "input_git_blob": blob,
    "input_sha256": hashlib.sha256(payload).hexdigest(),
    "question": "Visit-level depth shifts versus pipeline spread",
    "method": "For each visit, compare the median pipeline depth with the first three visit medians and express the shift relative to that visit’s full pipeline range.",
    "headline": headline,
    "columns": columns,
    "rows": out,
    "boundary": "The range is descriptive, not an uncertainty; stellar contamination and correlated reductions prohibit a detection inference.",
}
print(json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False))
