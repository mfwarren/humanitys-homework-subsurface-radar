"""Verify the data manifest and reproduce the example in a trusted checkout."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
data = root / "data"
seen = set()
with (data / "manifest.csv").open(encoding="utf-8", newline="") as stream:
    for row in csv.DictReader(stream):
        item = (data / row["file"]).resolve()
        if not item.is_relative_to(data.resolve()) or item in seen:
            sys.exit("Invalid or repeated data path")
        if not all(row.get(k) for k in ("creator_or_source", "review_date", "rights", "provenance")):
            sys.exit("Missing attribution: " + row["file"])
        if hashlib.sha256(item.read_bytes()).hexdigest() != row["sha256"]:
            sys.exit("Changed data: " + row["file"])
        seen.add(item)
actual = {p.resolve() for p in data.rglob("*") if p.is_file() and p.name not in {"README.md", "manifest.csv", ".DS_Store"}}
if actual != seen or not seen:
    sys.exit("Data and manifest differ")
result = subprocess.run([sys.executable, "-I", str(root / "examples/baseline.py")],
                        capture_output=True, text=True, check=True, timeout=20)
if result.stdout != (root / "examples/expected.txt").read_text(encoding="utf-8"):
    sys.exit("Example did not reproduce. Inspect its output before changing expectations.")
print(f"Verified {len(seen)} data files and reproduced the baseline.")
