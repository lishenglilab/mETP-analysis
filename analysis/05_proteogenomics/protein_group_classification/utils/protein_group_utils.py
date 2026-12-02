#!/usr/bin/env python3
"""Protein accession and protein-group helper functions."""

from __future__ import annotations

import re


def uniprot_primary(accession: str) -> str:
    acc = str(accession).strip()
    if not acc:
        return ""
    if ";" in acc:
        acc = acc.split(";")[0].strip()
    if acc.startswith(("sp|", "tr|")):
        parts = acc.split("|")
        return parts[1] if len(parts) > 1 else acc
    if acc.startswith(("sp_", "tr_")):
        parts = acc.split("_")
        return parts[1] if len(parts) > 1 else acc
    return acc


def classify_accession(accession: str) -> str:
    acc = str(accession)
    if acc.startswith(("sp_", "tr_", "sp|", "tr|")):
        return "uniprot"
    if acc.startswith(("lcl_", "lcl|")):
        return "predicted"
    return "unknown"


def split_accessions(text: str) -> list[str]:
    if not str(text).strip():
        return []
    return [x.strip() for x in re.split(r"[;,| ]+", str(text)) if x.strip()]


def length_bin(length) -> str:
    try:
        n = int(float(str(length).replace(",", "")))
    except Exception:
        return "unknown"
    if n <= 30:
        return "<=30 aa"
    if n <= 50:
        return "31-50 aa"
    if n <= 100:
        return "51-100 aa"
    if n <= 300:
        return "101-300 aa"
    return ">300 aa"
