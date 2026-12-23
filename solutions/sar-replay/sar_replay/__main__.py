"""Run the public replay and optionally export a report and 3D explorer."""

import argparse
import json
from pathlib import Path

from . import experiment, viewer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--refit",
        action="store_true",
        help="refit the reference section and eight scene grids from tracked offsets",
    )
    parser.add_argument("--json", type=Path, help="write the numerical report")
    parser.add_argument("--viewer", type=Path, help="build a self-contained HTML viewer")
    args = parser.parse_args()
    experiment.verify_manifest()
    report = experiment.run(args.refit)
    print("Verified", report["controls"]["decisions"], "stored P5/P10 decisions")
    for batch in ("holdout", "open"):
        row = report["selection"][batch]
        print(batch, len(row["lines"]), "lines, outright wins", row["wins"])
    print("Full-fit coverage, inside / plane-matched outside")
    for site, result in report["comparison"].items():
        tails = result["combined"]["tails"]["10"]
        print(
            f"{site:7}", *(f"{key} {t['inside']:.2f}% / {t['outside']:.2f}%" for key, t in tails.items())
        )
    print("Exploratory scores only. Physical depth and density remain uncalibrated.")
    if args.json:
        args.json.write_text(
            json.dumps(report, indent=2, allow_nan=False, default=lambda x: x.tolist()) + "\n"
        )
    if args.viewer:
        viewer.build(args.viewer)


if __name__ == "__main__":
    main()
