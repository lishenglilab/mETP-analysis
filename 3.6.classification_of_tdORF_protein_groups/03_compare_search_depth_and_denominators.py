#!/usr/bin/env python3
"""Compare Search-U and Search-C protein denominators and peptide/PSM depth."""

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
    if (args.input_dir / "protein_denominator_summary.tsv").exists():
        df = read_tsv(args.input_dir / "protein_denominator_summary.tsv")
        write_tsv(df, args.output_dir / "protein_denominator_summary.tsv")
        rows.append({"output": "protein_denominator_summary.tsv", "description": "Panel A protein-entry/master-group denominator table."})
    if (args.input_dir / "search_depth_peptide_psm_summary.tsv").exists():
        df = read_tsv(args.input_dir / "search_depth_peptide_psm_summary.tsv")
        write_tsv(df, args.output_dir / "search_depth_peptide_psm_summary.tsv")
        rows.append({"output": "search_depth_peptide_psm_summary.tsv", "description": "Search-U/Search-C high-confidence peptide and PSM depth."})
    copy_if_exists(args.input_dir / "panel_A2_peptide_psm_depth_summary.tsv", args.output_dir / "panel_A2_peptide_psm_depth_summary.tsv")
    write_tsv(pd.DataFrame(rows), args.output_dir / "search_depth_denominator_log.tsv")
    print(f"[DONE] Search-depth and denominator summaries written to {args.output_dir}")


if __name__ == "__main__":
    main()
