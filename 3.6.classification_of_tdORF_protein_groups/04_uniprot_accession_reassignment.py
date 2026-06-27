#!/usr/bin/env python3
"""Analyze UniProt accession overlap, reassignment, and Search-C group context."""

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
    for name in [
        "uniprot_accession_reassignment_summary.tsv",
        "uniprot_accession_reassignment_detail_head20.tsv",
        "searchC_group_context_for_SearchU_accessions.tsv",
    ]:
        if copy_if_exists(args.input_dir / name, args.output_dir / name):
            rows.append({"output": name, "action": "copied_or_schema_example"})
    if (args.input_dir / "FigS_B1_uniprot_accession_detection_overlap.plot_data.tsv").exists():
        df = read_tsv(args.input_dir / "FigS_B1_uniprot_accession_detection_overlap.plot_data.tsv")
        write_tsv(df, args.output_dir / "uniprot_accession_overlap_plot_data.tsv")
        rows.append({"output": "uniprot_accession_overlap_plot_data.tsv", "action": "copied_plot_data"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "uniprot_accession_reassignment_log.tsv")
    print("[DONE] UniProt accession reassignment outputs prepared")


if __name__ == "__main__":
    main()
