"""Reconstruct S20A/B from group-level evidence in the historical attachment."""
import argparse
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import load_workbook


CONTEXTS = ("tdORF-only group", "Mixed group")
SUPPORT = ("At least one tdORF-only-mapped peptide", "Only shared peptides")
SOURCE_CONTEXTS = {"tdORF-only group": CONTEXTS[0], "UniProt/tdORF mixed group": CONTEXTS[1]}


def group_counts(path):
    workbook = load_workbook(path, read_only=True, data_only=True)
    counts = Counter()
    group_ids = set()
    try:
        rows = iter(workbook["Table S5"].values)
        next(rows)
        header = next(rows)
        if len(header) < 9 or "group" not in str(header[0]).lower():
            raise ValueError("Expected the historical group-level attachment schema")
        for row in rows:
            group_id, _, master_type, context, _, _, specific, *_ = row
            if group_id is None:
                continue
            if group_id in group_ids:
                raise ValueError(f"Duplicate protein group ID: {group_id}")
            group_ids.add(group_id)
            if master_type == "tdORF master":
                if context not in SOURCE_CONTEXTS or not str(specific).isascii() or not str(specific).isdigit():
                    raise ValueError(f"Unexpected evidence fields for group {group_id}")
                counts[SOURCE_CONTEXTS[context], SUPPORT[int(int(specific) == 0)]] += 1
    finally:
        workbook.close()
    if any(sum(counts[context, support] for support in SUPPORT) == 0 for context in CONTEXTS):
        raise ValueError("Both historical group contexts must be present")
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("historical_workbook", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    counts = group_counts(args.historical_workbook)
    args.output_dir.mkdir(parents=True, exist_ok=False)
    total = sum(counts.values())
    with (args.output_dir / "S20AB_counts.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["context", "evidence", "count", "all_group_fraction", "within_context_fraction"])
        for context in CONTEXTS:
            subtotal = sum(counts[context, support] for support in SUPPORT)
            for support in SUPPORT:
                count = counts[context, support]
                writer.writerow([context, support, count, count / total, count / subtotal])

    colors = ("#2166ac", "#999999")
    categories = [(CONTEXTS[0], SUPPORT[0]), (CONTEXTS[1], SUPPORT[1]),
                  (CONTEXTS[1], SUPPORT[0]), (CONTEXTS[0], SUPPORT[1])]
    heights = [counts[k] for k in categories]
    fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
    bars = ax.bar(range(4), heights, color=[colors[SUPPORT.index(support)] for _, support in categories])
    ax.bar_label(bars, labels=[f"{n:,}\n({100*n/total:.1f}%)" for n in heights], padding=3)
    ax.set_xticks(range(4), [f"{c}\n{s}" for c, s in categories], rotation=22, ha="right", fontsize=8)
    ax.set_ylabel("Count of tdORF master protein groups")
    ax.set_ylim(0, max(heights) * 1.2)
    fig.savefig(args.output_dir / "S20A.pdf")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(5.2, 4.5), layout="constrained")
    bottom = [0.0] * len(CONTEXTS)
    for support, color in reversed(tuple(zip(SUPPORT, colors))):
        numbers = [counts[c, support] for c in CONTEXTS]
        percent = [100*n/sum(counts[c, s] for s in SUPPORT) for c, n in zip(CONTEXTS, numbers)]
        ax.bar(CONTEXTS, percent, bottom=bottom, color=color, label=support)
        for i, (n, pct) in enumerate(zip(numbers, percent)):
            if pct >= 5:
                ax.text(i, bottom[i] + pct / 2, f"{n:,}\n({pct:.1f}%)", ha="center", va="center")
            else:
                ax.annotate(f"{n:,} ({pct:.1f}%)", (i, bottom[i] + pct / 2),
                            xytext=(0, -12), textcoords="offset points", ha="center", fontsize=8)
        bottom = [base + value for base, value in zip(bottom, percent)]
    ax.set_ylabel("Within-context percentage")
    ax.set_ylim(-7, 100)
    ax.legend(fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.01), frameon=False)
    fig.savefig(args.output_dir / "S20B.pdf")
    plt.close(fig)


if __name__ == "__main__":
    main()
