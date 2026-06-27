#!/usr/bin/env python3
"""Peptide sequence and PD mapping helper functions."""

from __future__ import annotations

import re

from .protein_group_utils import classify_accession


def clean_peptide_sequence(text: str) -> str:
    seq = "" if text is None else str(text).strip()
    match = re.match(r"^\[[^\]]*\]\.(.*)\.\[[^\]]*\]$", seq)
    if match:
        seq = match.group(1)
    return re.sub(r"[^A-Z]", "", seq.upper())


def classify_pd_mapping(parent_accessions: list[str]) -> str:
    classes = [classify_accession(acc) for acc in parent_accessions]
    has_uniprot = "uniprot" in classes
    has_predicted = "predicted" in classes
    if has_uniprot and not has_predicted:
        return "UniProt-only"
    if has_uniprot and has_predicted:
        return "Shared"
    if has_predicted and not has_uniprot:
        return "Predicted-only"
    return "Unknown"
