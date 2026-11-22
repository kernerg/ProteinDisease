#!/usr/bin/env python3
"""Audit and assemble manuscript outputs from one results directory.

The register records an explicit producer and dependencies for each artifact.
Rendering is separate from model fitting: this command never submits jobs or
silently borrows an earlier analysis. Missing items stay visible in the report.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--render-available", action="store_true")
    parser.add_argument("--only", nargs="+", help="Exact artifact names from figures/figure_index.tsv")
    args = parser.parse_args()
    package = Path(__file__).resolve().parents[1]
    results = args.results.resolve(strict=True)
    register = package / "figures/figure_index.tsv"
    with register.open(newline="") as handle:
        entries = list(csv.DictReader(handle, delimiter="\t"))
    if args.only:
        unknown = set(args.only) - {entry["artifact"] for entry in entries}
        if unknown:
            parser.error("Unknown figure/table name: " + ", ".join(sorted(unknown)))
        entries = [entry for entry in entries if entry["artifact"] in args.only]
    report = []
    for entry in entries:
        target = results / entry["output"]
        target.resolve().relative_to(results)
        missing = [name for name in entry["dependencies"].split(";")
                   if name and not (results / name).is_file()]
        status = "MISSING"
        detail = "; ".join(missing)
        # Commands are JSON arrays, not shell text. The register is part of
        # the reviewed code; paths are supplied by the analyst at runtime.
        if args.render_available and entry["command"] and not missing:
            commands = json.loads(entry["command"])
            target.parent.mkdir(parents=True, exist_ok=True)
            for command in commands:
                command = [s.format(results=str(results), package=str(package),
                                    output=str(target), outdir=str(target.parent))
                           for s in command]
                completed = subprocess.run(command, cwd=package, capture_output=True, text=True)
                if completed.returncode:
                    status = "FAILED"
                    detail = completed.stderr[-2000:]
                    break
        if status != "FAILED" and target.is_file() and target.stat().st_size:
            status = "RETAINED_DESIGN" if entry["design"] == "retained" else "PRESENT"
            detail = entry["note"]
        elif status != "FAILED" and missing:
            status = "MISSING_INPUT"
        row = dict(entry, status=status, detail=detail,
                   sha256=hashlib.sha256(target.read_bytes()).hexdigest() if target.is_file() else "")
        report.append(row)
    directory = results / "figures"
    directory.mkdir(exist_ok=True)
    with (directory / "figure_status.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(report[0]), delimiter="\t")
        writer.writeheader(); writer.writerows(report)
    counts = {status: sum(row["status"] == status for row in report)
              for status in sorted({row["status"] for row in report})}
    (directory / "figure_status.json").write_text(json.dumps(counts, indent=2) + "\n")
    print(json.dumps(counts, sort_keys=True))
    print("PRESENT checks the artifact, not a certified SourceData-to-result replay.")
    return 1 if any(row["status"] in {"MISSING", "MISSING_INPUT", "FAILED"} for row in report) else 0


if __name__ == "__main__":
    raise SystemExit(main())
