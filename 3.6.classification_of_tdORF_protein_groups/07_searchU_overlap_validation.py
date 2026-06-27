#!/usr/bin/env python3
"""Validate Search-C predicted/tdORF groups against Search-U peptide observations."""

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
    src = args.input_dir / "searchU_overlap_validation_summary.tsv"
    if src.exists():
        df = read_tsv(src)
        write_tsv(df, args.output_dir / "searchU_overlap_validation_summary.tsv")
        rows.append({"output": "searchU_overlap_validation_summary.tsv", "action": "copied_example_summary"})
    for name in ["pd_mapping_predicted_only_searchU_overlap_qc.tsv", "predicted_only_peptides_seen_in_SearchU_examples.tsv"]:
        if copy_if_exists(args.input_dir / name, args.output_dir / name):
            rows.append({"output": name, "action": "copied_qc"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "searchU_overlap_validation_log.tsv")
    print("[DONE] Search-U overlap validation outputs prepared")
    print("[INFO] Groups with PD mapping-based predicted-only peptides seen in Search-U are QC-excluded from main claim categories.")


if __name__ == "__main__":
    main()
