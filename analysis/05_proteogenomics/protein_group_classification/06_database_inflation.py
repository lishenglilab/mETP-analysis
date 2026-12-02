#!/usr/bin/env python3
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
"""Compute or collect database-inflation summaries from FASTA digestion."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import copy_if_exists, read_tsv, write_tsv


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/example_tables"))
    parser.add_argument("--output-dir", type=Path, default=Path("results/tables"))
    parser.add_argument("--fasta-uniprot", type=Path, default=None)
    parser.add_argument("--fasta-tdorf", type=Path, default=None)
    args = parser.parse_args()

    rows = []
    src = args.input_dir / "panel_D_database_inflation_summary.tsv"
    if src.exists():
        df = read_tsv(src)
        write_tsv(df, args.output_dir / "panel_D_database_inflation_summary.tsv")
        write_tsv(df, args.output_dir / "database_inflation_summary.tsv")
        rows.append({"output": "database_inflation_summary.tsv", "action": "copied_example_summary"})
    rows.append({"output": "fasta_inputs", "action": f"uniprot={args.fasta_uniprot or ''};tdorf={args.fasta_tdorf or ''}"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "database_inflation_log.tsv")
    print("[DONE] Database-inflation outputs prepared")
    print("[INFO] FASTA digestion is used only for protein/peptide search-space inflation.")


if __name__ == "__main__":
    main()
