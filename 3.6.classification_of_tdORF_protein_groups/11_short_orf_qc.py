#!/usr/bin/env python3
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
"""Summarize short-ORF claim strength and q-value retention QC."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    args = parser.parse_args()

    rows = []
    for src_name, dst_name in [
        ("short_orf_claim_strength_summary.tsv", "short_orf_claim_strength_summary.tsv"),
        ("short_orf_qvalue_retention_summary.tsv", "short_orf_qvalue_retention_summary.tsv"),
        ("short_orf_claim_strength_by_length_bin.tsv", "short_orf_claim_strength_by_length_bin.tsv"),
        ("short_orf_qvalue_retention_by_length_bin.tsv", "short_orf_qvalue_retention_by_length_bin.tsv"),
    ]:
        if copy_if_exists(args.input_dir / src_name, args.output_dir / dst_name):
            rows.append({"output": dst_name, "action": "copied_example_summary"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "short_orf_qc_log.tsv")
    print("[DONE] short-ORF QC outputs prepared")
    print("[INFO] Short ORF candidates require conservative interpretation because tryptic peptide observability is limited.")


if __name__ == "__main__":
    main()
