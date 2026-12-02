#!/usr/bin/env python3
"""Plotting helpers for final figure scripts."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "pdf.use14corefonts": False,
            "savefig.dpi": 300,
        }
    )


def parse_formats(text: str) -> list[str]:
    formats = [x.strip().lower().lstrip(".") for x in text.split(",") if x.strip()]
    supported = {"pdf", "png", "svg"}
    bad = sorted(set(formats) - supported)
    if bad:
        raise SystemExit(f"Unsupported figure format(s): {', '.join(bad)}")
    return formats or ["pdf", "png", "svg"]


def save_all(fig, out_dir: Path, stem: str, formats: Iterable[str]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in formats:
        fig.savefig(out_dir / f"{stem}.{ext}", bbox_inches="tight")
