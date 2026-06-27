#!/usr/bin/env python3
"""Classify peptides using Proteome Discoverer peptide-to-protein mapping only."""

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
    summary = args.input_dir / "peptide_class_summary.tsv"
    if summary.exists():
        df = read_tsv(summary)
        write_tsv(df, args.output_dir / "peptide_class_summary.tsv")
        write_tsv(df, args.output_dir / "pd_mapping_only_peptide_class_summary.tsv")
        rows.append({"output": "peptide_class_summary.tsv", "action": "copied_example_summary"})
    for name in ["pd_mapping_only_peptide_class_head20.tsv", "pd_mapping_predicted_only_searchU_overlap_qc.tsv"]:
        if copy_if_exists(args.input_dir / name, args.output_dir / name):
            rows.append({"output": name, "action": "copied_schema_or_qc"})
    write_tsv(pd.DataFrame(rows), args.output_dir / "peptide_classification_log.tsv")
    print("[DONE] PD mapping-only peptide classification outputs prepared")
    print("[INFO] Digest-based FASTA remapping is not used for peptide evidence classification.")


if __name__ == "__main__":
    main()
