#!/usr/bin/env python3

import re
import argparse
from collections import Counter
from pathlib import Path

from matplotlib.lines import Line2D

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


BIN_ORDER = ["0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", ">10"]

PLATFORM_LABEL = {
    "ont": "ONT DRS",
    "illumina": "Illumina RNA-seq",
}


def bin_n_transcripts(n: int) -> str:
    if n > 10:
        return ">10"
    return str(int(n))


def parse_sample_from_file(path: Path, platform: str) -> str:
    name = path.name
    # distTables_ont_F2-1.tsv or distTables_illumina_F2-1.tsv
    pattern = rf"^distTables_{platform}_(.+)\.tsv$"
    m = re.match(pattern, name)
    if not m:
        raise ValueError(f"Cannot parse sample_id from {path}")
    return m.group(1)


def read_disttable(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    required = {"annotationTxId", "readClassId", "readCount", "compatible"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"{path} missing required columns: {missing}")

    # Normalize compatible column to bool
    comp = df["compatible"].astype(str).str.lower()
    df["_compatible_bool"] = comp.isin(["true", "t", "1", "yes"])

    return df


def summarize_one_file(path: Path, platform: str) -> tuple[pd.DataFrame, dict]:
    sample_id = parse_sample_from_file(path, platform)
    df = read_disttable(path)

    # readCount should be constant per readClassId, but use max as robust fallback.
    read_counts = (
        df.groupby("readClassId", as_index=False)["readCount"]
        .max()
        .rename(columns={"readCount": "read_count"})
    )

    compatible_df = df[df["_compatible_bool"]].copy()

    if compatible_df.empty:
        n_tx = pd.DataFrame(columns=["readClassId", "n_assigned_transcripts"])
    else:
        n_tx = (
            compatible_df.groupby("readClassId")["annotationTxId"]
            .nunique()
            .reset_index()
            .rename(columns={"annotationTxId": "n_assigned_transcripts"})
        )

    per_class = read_counts.merge(n_tx, on="readClassId", how="left")
    per_class["n_assigned_transcripts"] = (
        per_class["n_assigned_transcripts"].fillna(0).astype(int)
    )
    per_class["transcript_count_bin"] = per_class["n_assigned_transcripts"].map(bin_n_transcripts)

    total_read_count = per_class["read_count"].sum()

    summary = (
        per_class.groupby("transcript_count_bin", as_index=False)["read_count"]
        .sum()
    )

    # Ensure all bins present
    summary = (
        pd.DataFrame({"transcript_count_bin": BIN_ORDER})
        .merge(summary, on="transcript_count_bin", how="left")
        .fillna({"read_count": 0})
    )

    summary["sample_id"] = sample_id
    summary["platform"] = platform
    summary["platform_label"] = PLATFORM_LABEL[platform]
    summary["total_read_count"] = total_read_count
    summary["fraction"] = summary["read_count"] / total_read_count if total_read_count > 0 else np.nan
    summary["n_read_classes"] = len(per_class)

    summary = summary[
        [
            "sample_id",
            "platform",
            "platform_label",
            "transcript_count_bin",
            "read_count",
            "total_read_count",
            "fraction",
            "n_read_classes",
        ]
    ]

    counts_by_class = df.groupby("readClassId")["readCount"].nunique()
    qc = {
        "sample_id": sample_id,
        "platform": platform,
        "file": str(path),
        "n_rows": len(df),
        "missing_class_rows": int(df["readClassId"].isna().sum()),
        "missing_weight_rows": int(df["readCount"].isna().sum()),
        "missing_compatible_annotation_rows": int(compatible_df["annotationTxId"].isna().sum()),
        "conflicting_class_weights": int((counts_by_class > 1).sum()),
        "compatible_tokens": repr(df["compatible"].astype(str).str.lower().value_counts().sort_index().to_dict()),
        "n_read_classes": len(per_class),
        "total_read_count": total_read_count,
        "max_n_assigned_transcripts": int(per_class["n_assigned_transcripts"].max()),
        "n_zero_compatible_read_classes": int((per_class["n_assigned_transcripts"] == 0).sum()),
        "n_one_compatible_read_classes": int((per_class["n_assigned_transcripts"] == 1).sum()),
        "n_multi_compatible_read_classes": int((per_class["n_assigned_transcripts"] >= 2).sum()),
    }

    return summary, qc


def collect_files(run_dir: Path) -> list[tuple[str, Path]]:
    files = []
    for platform in ["ont", "illumina"]:
        pdir = run_dir / "per_sample" / platform
        pattern = f"distTables_{platform}_*.tsv"
        for path in sorted(pdir.glob(f"*/{pattern}")):
            files.append((platform, path))
    return files


def summarize_across_samples(source: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (platform, platform_label, bin_name), g in source.groupby(
        ["platform", "platform_label", "transcript_count_bin"], sort=False
    ):
        vals = g["fraction"].dropna().to_numpy()
        n = len(vals)
        mean = float(np.mean(vals)) if n else np.nan
        sd = float(np.std(vals, ddof=1)) if n > 1 else np.nan
        sem = sd / np.sqrt(n) if n > 1 else np.nan
        q25, median, q75 = np.quantile(vals, [0.25, 0.5, 0.75]) if n else (np.nan, np.nan, np.nan)
        rows.append(
            {
                "platform": platform,
                "platform_label": platform_label,
                "transcript_count_bin": bin_name,
                "n_samples": n,
                "mean_fraction": mean,
                "sd_fraction": sd,
                "sem_fraction": sem,
                "median_fraction": median,
                "q25_fraction": q25,
                "q75_fraction": q75,
            }
        )

    out = pd.DataFrame(rows)
    out["transcript_count_bin"] = pd.Categorical(
        out["transcript_count_bin"], categories=BIN_ORDER, ordered=True
    )
    out = out.sort_values(["platform", "transcript_count_bin"])
    out["transcript_count_bin"] = out["transcript_count_bin"].astype(str)
    return out


def plot_boxplot(source: pd.DataFrame, out_pdf: Path, out_png: Path) -> None:
    # Explicit platform colors: keep box, points, and legend consistent
    platform_colors = {
        "ont": "#1f77b4",       # blue
        "illumina": "#e377c2",  # pink
    }

    fig, ax = plt.subplots(figsize=(8.4, 4.8))

    offsets = {"ont": -0.18, "illumina": 0.18}
    widths = 0.28
    rng = np.random.default_rng(1)

    for i, bin_name in enumerate(BIN_ORDER):
        for platform in ["ont", "illumina"]:
            vals = source[
                (source["transcript_count_bin"] == bin_name)
                & (source["platform"] == platform)
            ]["fraction"].dropna().to_numpy()

            if len(vals) == 0:
                continue

            pos = i + offsets[platform]
            color = platform_colors[platform]

            bp = ax.boxplot(
                vals,
                positions=[pos],
                widths=widths,
                showfliers=False,
                patch_artist=True,
                boxprops=dict(facecolor=color, edgecolor=color, alpha=0.28, linewidth=1.4),
                whiskerprops=dict(color=color, linewidth=1.2),
                capprops=dict(color=color, linewidth=1.2),
                medianprops=dict(color=color, linewidth=1.6),
            )

            jitter = rng.normal(loc=0, scale=0.035, size=len(vals))
            ax.scatter(
                np.full(len(vals), pos) + jitter,
                vals,
                s=10,
                alpha=0.45,
                linewidths=0,
                color=color,
            )

    ax.set_xticks(np.arange(len(BIN_ORDER)))
    ax.set_xticklabels(BIN_ORDER)
    ax.set_xlabel("Number of compatible transcripts per Bambu read class")
    ax.set_ylabel("Per-sample fraction of reads/fragments")
    ax.set_ylim(bottom=0)
    ax.set_title("Per-sample compatible transcript count distribution")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Legend with colors matching the plotted data
    legend_handles = [
        Line2D(
            [0], [0],
            marker="o",
            linestyle="",
            markersize=6,
            markerfacecolor=platform_colors["ont"],
            markeredgecolor=platform_colors["ont"],
            alpha=0.8,
            label="ONT DRS",
        ),
        Line2D(
            [0], [0],
            marker="o",
            linestyle="",
            markersize=6,
            markerfacecolor=platform_colors["illumina"],
            markeredgecolor=platform_colors["illumina"],
            alpha=0.8,
            label="Illumina RNA-seq",
        ),
    ]
    ax.legend(handles=legend_handles, frameon=False, loc="upper right")

    fig.tight_layout()
    fig.savefig(out_pdf)
    fig.savefig(out_png, dpi=300)
    plt.close(fig)


def check_plot_source(source: pd.DataFrame) -> None:
    keys = ["platform", "sample_id"]
    samples = {platform: set(source.loc[source.platform == platform, "sample_id"])
               for platform in PLATFORM_LABEL}
    if (len(source) != 1680 or set(source.platform) != set(PLATFORM_LABEL)
            or len(samples["ont"]) != 70 or samples["ont"] != samples["illumina"]
            or source.duplicated(keys + ["transcript_count_bin"]).any()
            or not set(source.transcript_count_bin).issubset(BIN_ORDER)):
        raise ValueError("Expected 12 bins for 70 matched samples per platform.")
    for _, group in source.groupby(keys):
        total = group.total_read_count.iloc[0]
        counts = group.read_count.to_numpy()
        if (set(group.transcript_count_bin) != set(BIN_ORDER) or total <= 0
                or group.total_read_count.nunique() != 1 or counts.sum() != total
                or not np.all(np.isfinite(counts) & (counts >= 0) & (counts % 1 == 0))
                or not np.allclose(counts / total, group.fraction, atol=1e-15, rtol=0)):
            raise ValueError("Inconsistent bin counts, denominator, or fractions.")


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce Figure 1G from the full Bambu distTables or its archived counts.")
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--disttable-run-dir", type=Path)
    inputs.add_argument("--plot-source", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    qc = None
    if args.disttable_run_dir:
        files = collect_files(args.disttable_run_dir)
        sample_ids = Counter((platform, parse_sample_from_file(path, platform)) for platform, path in files)
        if len(files) != 140 or len(sample_ids) != 140:
            parser.error("Exactly 140 unique sample/platform distTables are required.")
        results = [summarize_one_file(path, platform) for platform, path in files]
        source = pd.concat([table for table, _ in results], ignore_index=True)
        qc = pd.DataFrame([row for _, row in results])
    else:
        source = pd.read_csv(args.plot_source, sep="\t", dtype={"transcript_count_bin": str},
                             float_precision="round_trip")
    check_plot_source(source)
    output = args.output_dir
    output.mkdir(parents=True, exist_ok=False)
    if qc is not None:
        qc.to_csv(output / "Figure1G_disttable_qc.tsv", sep="\t", index=False)
    source.to_csv(output / "Figure1G_counts.tsv", sep="\t", index=False)
    summarize_across_samples(source).to_csv(output / "Figure1G_summary.tsv", sep="\t", index=False)
    plot_boxplot(source, output / "Figure1G.pdf", output / "Figure1G.png")


if __name__ == "__main__":
    main()
