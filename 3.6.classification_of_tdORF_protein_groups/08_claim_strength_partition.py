#!/usr/bin/env python3
"""Partition Search-C predicted/tdORF master groups by claim strength."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, read_tsv, write_tsv


RULES = [
    {
        "category": "Conservative predicted-protein candidates",
        "rule": "Requires PD mapping-based tdORF-only peptide support absent from Search-U, plus >=2 tdORF-only peptides or one tdORF-only peptide with at least one enhanced-support condition.",
    },
    {
        "category": "Weak predicted-only peptide-supported candidates",
        "rule": "Requires tdORF-only peptide support absent from Search-U but does not meet the conservative enhanced-support OR rule.",
    },
    {
        "category": "Parsimony-sensitive / ambiguous groups",
        "rule": "No clear tdORF-only peptide support, shared/UniProt-explainable support, mixed groups, or parsimony-sensitive master assignment.",
    },
    {
        "category": "QC-excluded groups",
        "rule": "Decoy, contaminant, unresolved mapping, no high-confidence support, or tdORF-only peptide also observed in Search-U.",
    },
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    args = parser.parse_args()

    rows = []
    for name in [
        "claim_strength_partition_summary.tsv",
        "claim_strength_partition_criteria_short.tsv",
        "claim_strength_partition_detail_head20.tsv",
        "claim_strength_qc_excluded_groups_head20.tsv",
    ]:
        if copy_if_exists(args.input_dir / name, args.output_dir / name):
            rows.append({"output": name, "action": "copied_summary_or_schema_example"})
    write_tsv(pd.DataFrame(RULES), args.output_dir / "claim_strength_rules.tsv")
    rows.append({"output": "claim_strength_rules.tsv", "action": "wrote_release_rules"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "claim_strength_partition_log.tsv")
    print("[DONE] Claim-strength partition outputs prepared")
    print("[INFO] Conservative enhanced-support conditions are OR conditions, not AND conditions.")


if __name__ == "__main__":
    main()
