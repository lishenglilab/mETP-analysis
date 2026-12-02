#!/usr/bin/env python3
"""Shared I/O helpers for reviewer-response full analysis scripts."""

from __future__ import annotations

import gzip
import shutil
from pathlib import Path
from typing import Iterable

import pandas as pd


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def read_tsv(path: Path, **kwargs) -> pd.DataFrame:
    kwargs.setdefault("sep", "\t")
    kwargs.setdefault("dtype", str)
    kwargs.setdefault("keep_default_na", False)
    return pd.read_csv(path, **kwargs)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    ensure_dir(path.parent)
    compression = "gzip" if str(path).endswith(".gz") else None
    df.to_csv(path, sep="\t", index=False, compression=compression)


def copy_if_exists(src: Path, dst: Path) -> bool:
    if not src.exists():
        return False
    ensure_dir(dst.parent)
    shutil.copy2(src, dst)
    return True


def head_gzip_tsv(src: Path, dst: Path, n: int = 20) -> bool:
    if not src.exists():
        return False
    ensure_dir(dst.parent)
    with gzip.open(src, "rt", errors="replace") as fin, dst.open("w") as fout:
        for i, line in enumerate(fin):
            if i > n:
                break
            fout.write(line)
    return True


def write_manifest(rows: Iterable[dict], path: Path) -> None:
    write_tsv(pd.DataFrame(list(rows)), path)


def detect_column(columns: Iterable[str], candidates: Iterable[str]) -> str:
    cols = list(columns)
    lower = {str(c).lower(): c for c in cols}
    for cand in candidates:
        if cand.lower() in lower:
            return lower[cand.lower()]
    normalized = {normalize_token(c): c for c in cols}
    for cand in candidates:
        token = normalize_token(cand)
        if token in normalized:
            return normalized[token]
        for norm, col in normalized.items():
            if token and token in norm:
                return col
    return ""


def normalize_token(text: str) -> str:
    return "".join(ch for ch in str(text).lower() if ch.isalnum())
