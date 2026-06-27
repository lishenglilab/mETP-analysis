#!/usr/bin/env python3
"""Summarize q<=0.01 peptide q-value sensitivity for predicted-only-supported groups."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, read_tsv, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    args = parser.parse_args()

    rows = []
    for src_name, dst_name in [
        ("qvalue_retention_summary.tsv", "qvalue_retention_summary.tsv"),
        ("qvalue_retention_predicted_only_supported_summary.tsv", "qvalue_retention_predicted_only_supported_summary.tsv"),
        ("qvalue_retention_predicted_only_supported_detail_head20.tsv", "qvalue_retention_predicted_only_supported_detail_head20.tsv"),
    ]:
        if copy_if_exists(args.input_dir / src_name, args.output_dir / dst_name):
            rows.append({"output": dst_name, "action": "copied_summary_or_schema_example"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "qvalue_sensitivity_log.tsv")
    print("[DONE] q<=0.01 sensitivity outputs prepared")
    print("[INFO] q<=0.01 retention is a peptide q-value sensitivity analysis, not a subgroup-specific FDR estimate.")


if __name__ == "__main__":
    main()
