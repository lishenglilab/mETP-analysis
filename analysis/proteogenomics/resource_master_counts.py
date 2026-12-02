"""Tally master protein groups from the historical group-level workbook."""
import argparse
import csv
from collections import Counter
from pathlib import Path
from openpyxl import load_workbook


def group_counts(path):
    wb = load_workbook(path, read_only=True, data_only=True)
    counts = Counter()
    keys = set()
    try:
        rows = iter(wb["Table S5"].values)
        next(rows)  # Title above the real header in the historical attachment.
        header = next(rows)
        key_col = header.index("Protein group ID")
        class_col = header.index("Master category")
        for row in rows:
            if not any(value is not None for value in row):
                continue
            key = row[key_col]
            category = row[class_col]
            if key is None or category is None or key in keys:
                raise ValueError("Each master group needs a unique ID and category")
            keys.add(key)
            counts[category] += 1
    finally:
        wb.close()
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    counts = group_counts(args.workbook)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    with (args.output_dir / "Master_group_counts.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("master_category", "groups"))
        writer.writerows(sorted(counts.items()))
    print(f"Distinct protein groups: {sum(counts.values())}")


if __name__ == "__main__":
    main()
