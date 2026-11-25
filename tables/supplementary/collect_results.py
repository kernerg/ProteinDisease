#!/usr/bin/env python3
"""Collect numerical results for Supplementary Table 2 without refitting models.

The accompanying results_sources.tsv is the worksheet plan. Each row names
one generated result and the script responsible for producing it. All paths
are relative to the results directory chosen by the analyst; no laboratory
paths or historical output directories are searched automatically.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys


# These are participant identifiers, not legitimate aggregate-result columns.
# This check catches common mistakes; it does not replace disclosure review.
PARTICIPANT_COLUMNS = {"eid", "iid", "participant_id", "sample_id", "f_iid", "f_fid"}


def read_table(path, skip_lines=0):
    """Read a CSV/TSV as text so exporting never rounds scientific values."""
    delimiter = "," if path.suffix == ".csv" else "\t"
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for _ in range(skip_lines):
            next(handle)
        reader = csv.DictReader(handle, delimiter=delimiter)
        columns = reader.fieldnames
        if not columns or len(set(columns)) != len(columns):
            raise ValueError("Missing or duplicate column names")
        if PARTICIPANT_COLUMNS.intersection(name.lower() for name in columns):
            raise ValueError("Participant identifier column: aggregate review required")
        rows = list(reader)
    if not rows or any(None in row or None in row.values() for row in rows):
        raise ValueError("Empty table or inconsistent number of fields")
    return columns, rows


def write_table(path, columns, rows):
    """Write one worksheet's numerical source as a plain, portable TSV."""
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def result_path(results_root, relative_path):
    """Require generated inputs to remain inside the chosen results folder."""
    candidate = (results_root / relative_path).resolve()
    candidate.relative_to(results_root)
    if Path(relative_path).is_absolute():
        raise ValueError("Use a path relative to the results directory")
    return candidate


def inspect_result(specification, results_root):
    """Check one input and return its data, or a clear missing-result reason."""
    entry = dict(specification)
    entry.update(status="MISSING", rows=0, sha256="", exported_file="")
    if not entry["result_path"]:
        entry["detail"] = entry["note"] or "Producer/input mapping remains unresolved"
        return entry, None
    try:
        path = result_path(results_root, entry["result_path"])
        if not path.is_file():
            entry["detail"] = "Run or stage the documented producer output"
            return entry, None
        columns, rows = read_table(path, int(entry.get("skip_lines", "0")))
        required = set(filter(None, entry["required_columns"].split(";")))
        if not required.issubset(columns):
            raise ValueError("Missing columns: " + ", ".join(sorted(required - set(columns))))
        if entry["expected_rows"] and len(rows) != int(entry["expected_rows"]):
            raise ValueError(f"Expected {entry['expected_rows']} rows; found {len(rows)}")
        # Some numerical files contain full-sample and deletion rows. Select
        # full-sample rows only when the worksheet plan explicitly requests it.
        if entry["point_only"] == "yes":
            if "replicate" not in columns:
                raise ValueError("Point-only selection requires a replicate column")
            rows = [row for row in rows if row["replicate"] == "0"]
            if not rows:
                raise ValueError("No full-sample rows (replicate 0)")
        entry.update(status="AVAILABLE", rows=len(rows), detail="Numerical input checks passed",
                     sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        return entry, (columns, rows)
    except (OSError, ValueError, csv.Error) as error:
        entry.update(status="INVALID", detail=str(error))
        return entry, None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results_root", type=Path)
    parser.add_argument("output_directory", type=Path)
    parser.add_argument("--submission", action="store_true", help="Use the current submission worksheet list")
    parser.add_argument("--allow-incomplete", action="store_true",
                        help="Create a review export that explicitly lists missing analyses")
    arguments = parser.parse_args()
    results_root = arguments.results_root.resolve(strict=True)
    output = arguments.output_directory.resolve()
    if output.exists():
        parser.error("Choose a new output directory; existing exports are preserved")

    # 1. Read the worksheet plan shipped with the package.
    plan_path = Path(__file__).with_name("results_sources.tsv")
    with plan_path.open(newline="", encoding="utf-8") as handle:
        plan = list(csv.DictReader(handle, delimiter="\t"))
    if arguments.submission:
        wanted = Path(__file__).with_name("submission_table2_sheets.txt").read_text().splitlines()
        by_name = {row["sheet"]: row for row in plan}
        absent = set(wanted) - set(by_name)
        if absent:
            raise ValueError("Unmapped submission worksheets: " + ", ".join(sorted(absent)))
        plan = [by_name[name] for name in wanted]
    names = [row["sheet"] for row in plan]
    if len(set(name.lower() for name in names)) != len(names):
        raise ValueError("Worksheet names must be unique")
    if any(len(name) > 31 or any(c in name for c in '[]:*?/\\') for name in names):
        raise ValueError("Invalid Excel worksheet name in results_sources.tsv")

    # 2. Check every analysis before writing any numerical worksheet.
    reviewed = [inspect_result(row, results_root) for row in plan]
    missing = sum(entry["status"] != "AVAILABLE" for entry, _ in reviewed)
    output.mkdir(parents=True)
    index = [entry for entry, _ in reviewed]
    if missing and not arguments.allow_incomplete:
        # The report is useful even when the submission table cannot be built.
        write_table(output / "table_index.tsv", list(index[0]), index)
        print(f"INCOMPLETE: {missing}/{len(plan)} analyses unavailable; see table_index.tsv")
        return 1

    # 3. Export checked numerical inputs without changing units or precision.
    # Missing analyses have index entries, never fabricated numerical rows.
    for entry, data in reviewed:
        if data is None:
            continue
        filename = entry["sheet"].lower().replace(" ", "_") + ".tsv"
        write_table(output / filename, *data)
        entry["exported_file"] = filename
    write_table(output / "table_index.tsv", list(index[0]), index)
    (output / "README.txt").write_text(
        "Supplementary Table 2. Numerical results of main and secondary analyses\n"
        "Each TSV is one worksheet; table_index.tsv records its source and scope.\n"
        "Values retain the units and precision of the analysis collector.\n"
        "AVAILABLE means input checks passed, not that SourceData replay is certified.\n"
        "Missing analyses must be resolved before a complete submission export.\n",
        encoding="utf-8",
    )
    print(f"{'REVIEW ONLY' if missing else 'PASS'}: {len(plan)-missing}/{len(plan)} numerical sheets exported")
    return 0


if __name__ == "__main__":
    sys.exit(main())
