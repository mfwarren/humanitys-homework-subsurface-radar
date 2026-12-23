"""Reproduce the launch example offline. Run from any directory with Python 3.10+."""
from pathlib import Path
import csv

DATA = Path(__file__).resolve().parents[1] / "data"


def rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


tests = rows("pilot.csv")
for mapped in [True, False]:
    group = [r for r in tests if (r["window"] == "mapped") == mapped]
    label = "Mapped" if mapped else "Nearby"
    print(f"{label}: {sum(int(r['flag']) for r in group)}/{len(group)}")
for row in rows("sensitivity.csv"):
    flags = [k for k in ["mapped", "near1", "near2", "near3"] if int(row[k])]
    print(f"{row['date_id']} | {row['height_change_m']} m | {', '.join(flags) or 'none'}")
