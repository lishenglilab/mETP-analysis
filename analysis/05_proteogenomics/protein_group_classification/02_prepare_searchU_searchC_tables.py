#!/usr/bin/env python3
"""Prepare Search-U and Search-C compact working tables from PD exports."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, read_tsv, write_tsv


COPY_NAMES = [
    "protein_denominator_summary.tsv",
    "search_depth_peptide_psm_summary.tsv",
    "panel_A2_peptide_psm_depth_summary.tsv",
    "groupInfo_qc.tsv",
    "abundance_column_to_groupInfo_mapping_qc.tsv",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--metadata-dir", type=Path, default=Path("data/example_metadata"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    parser.add_argument("--search-u-dir", type=Path, default=None, help="Optional directory with full Search-U PD export tables.")
    parser.add_argument("--search-c-dir", type=Path, default=None, help="Optional directory with full Search-C PD export tables.")
    args = parser.parse_args()

    rows = []
    for name in COPY_NAMES:
        copied = copy_if_exists(args.input_dir / name, args.output_dir / name)
        rows.append({"output": name, "action": "copied_example_table" if copied else "missing_example_table"})
    if args.search_u_dir:
        rows.append({"output": "search_u_dir", "action": f"user_supplied:{args.search_u_dir}"})
    if args.search_c_dir:
        rows.append({"output": "search_c_dir", "action": f"user_supplied:{args.search_c_dir}"})
    meta = args.metadata_dir / "groupInfo_sample_group.tsv"
    if meta.exists():
        df = read_tsv(meta)
        write_tsv(df, args.output_dir / "groupInfo_sample_group.tsv")
        rows.append({"output": "groupInfo_sample_group.tsv", "action": "copied_example_metadata"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "prepare_search_tables_log.tsv")
    print(f"[DONE] Prepared compact Search-U/Search-C tables in {args.output_dir}")


if __name__ == "__main__":
    main()
