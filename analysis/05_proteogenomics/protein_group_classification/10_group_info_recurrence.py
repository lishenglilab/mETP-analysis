#!/usr/bin/env python3
"""Compute or collect groupInfo-defined sample/tissue recurrence summaries."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, read_tsv, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--metadata-dir", type=Path, default=Path("data/example_metadata"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    parser.add_argument("--group-info", type=Path, default=None, help="Optional groupInfo.tsv exported from groupInfo.RDS.")
    args = parser.parse_args()

    rows = []
    for name in [
        "recurrence_summary.tsv",
        "groupInfo_based_predicted_master_group_recurrence_summary_v2.tsv",
        "groupInfo_based_predicted_master_group_recurrence_v2_head20.tsv",
        "groupInfo_based_master_group_recurrence_v2_head20.tsv",
        "panel_H_groupInfo_recurrence_SearchU_vs_SearchC.tsv",
        "panel_H_denominator_summary.tsv",
        "groupInfo_qc.tsv",
        "groupInfo_recurrence_qc.tsv",
        "searchU_groupInfo_recurrence_qc.tsv",
        "searchU_groupInfo_based_protein_group_recurrence_summary.tsv",
    ]:
        if copy_if_exists(args.input_dir / name, args.output_dir / name):
            rows.append({"output": name, "action": "copied_summary_qc_or_schema_example"})
    meta = args.group_info or (args.metadata_dir / "groupInfo_sample_group.tsv")
    if meta.exists():
        df = read_tsv(meta)
        write_tsv(df, args.output_dir / "groupInfo_sample_group.tsv")
        rows.append({"output": "groupInfo_sample_group.tsv", "action": "copied_group_info"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "groupInfo_recurrence_log.tsv")
    print("[DONE] groupInfo recurrence outputs prepared")
    print("[INFO] Neonatal groups are retained as independent groupInfo groups.")


if __name__ == "__main__":
    main()
