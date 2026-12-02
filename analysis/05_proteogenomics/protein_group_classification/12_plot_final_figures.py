#!/usr/bin/env python3
"""Plot reviewer-response QC figures from compact example tables.

The release package intentionally plots from small, already summarized tables.
The scientific counting rules are inherited from the source reviewer-response
analysis; this script only parameterizes paths and regenerates figure files.
"""

from __future__ import annotations

import argparse
import textwrap
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch


COLORS = {
    "blue": "#4477AA",
    "cyan": "#88CCEE",
    "green": "#228833",
    "yellow": "#DDCC77",
    "red": "#CC6677",
    "purple": "#AA4499",
    "gray": "#BBBBBB",
    "orange": "#EE7733",
    "black": "#222222",
}


def configure_matplotlib() -> None:
    plt.rcParams.update(
        {
            "figure.dpi": 120,
            "savefig.dpi": 300,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8.5,
        }
    )


def parse_formats(text: str) -> list[str]:
    formats = [x.strip().lower().lstrip(".") for x in text.split(",") if x.strip()]
    supported = {"pdf", "png", "svg"}
    bad = sorted(set(formats) - supported)
    if bad:
        raise SystemExit(f"Unsupported output format(s): {', '.join(bad)}")
    return formats or ["pdf", "png", "svg"]


def read_tsv(table_dir: Path, name: str) -> pd.DataFrame:
    path = table_dir / name
    if not path.exists():
        raise FileNotFoundError(f"Missing required table: {path}")
    return pd.read_csv(path, sep="\t")


def write_plot_data(df: pd.DataFrame, out_dir: Path, stem: str) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_dir / f"{stem}.plot_data.tsv", sep="\t", index=False)


def save_figure(fig, out_dir: Path, stem: str, formats: Iterable[str]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for ext in formats:
        fig.savefig(out_dir / f"{stem}.{ext}", bbox_inches="tight")


def label_bars(ax, bars, fmt="{:,.0f}", dy=0.02) -> None:
    ymax = max([float(bar.get_height()) for bar in bars] + [1.0])
    for bar in bars:
        height = float(bar.get_height())
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            height + ymax * dy,
            fmt.format(height),
            ha="center",
            va="bottom",
            fontsize=8.5,
        )


def autopct(values):
    total = float(sum(values))

    def inner(pct):
        if total <= 0:
            return "0\n0.0%"
        count = int(round(pct * total / 100.0))
        return f"{count:,}\n{pct:.1f}%"

    return inner


def wrap_labels(labels: Iterable[str], width: int = 18) -> list[str]:
    return ["\n".join(textwrap.wrap(str(label), width=width, break_long_words=False)) for label in labels]


def hide_top_right(ax) -> None:
    ax.spines[["top", "right"]].set_visible(False)


def plot_panel_A(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_A_protein_denominator_clarification"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(6.4, 3.8))
    bars = ax.bar(
        range(len(data)),
        data["count"],
        color=[COLORS["blue"], COLORS["green"], COLORS["purple"]][: len(data)],
    )
    label_bars(ax, bars)
    ax.set_xticks(range(len(data)))
    ax.set_xticklabels(wrap_labels(data["denominator"], width=16))
    ax.set_ylabel("Protein entries / master groups")
    ax.set_title("Panel A. Protein-level denominator clarification")
    ax.set_ylim(0, max(data["count"]) * 1.15)
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_A2(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    preferred = "FigS_A2_searchU_vs_searchC_peptide_PSM_depth.plot_data.tsv"
    fallback = "FigS_A2_searchU_peptide_PSM_depth.plot_data.tsv"
    stem = preferred.replace(".plot_data.tsv", "")
    if (table_dir / preferred).exists():
        data = read_tsv(table_dir, preferred)
        write_plot_data(data, out_dir, stem)
        data["metric"] = pd.Categorical(data["metric"], categories=["Peptides", "PSMs"], ordered=True)
        data["search"] = pd.Categorical(data["search"], categories=["Search-U", "Search-C"], ordered=True)
        data = data.sort_values(["metric", "search"])
        pivot = data.pivot(index="metric", columns="search", values="count").reindex(["Peptides", "PSMs"])
        x = np.arange(len(pivot.index))
        width = 0.34
        fig, ax = plt.subplots(figsize=(5.8, 3.8))
        bars_u = ax.bar(x - width / 2, pivot["Search-U"], width=width, color=COLORS["blue"], label="Search-U")
        bars_c = ax.bar(x + width / 2, pivot["Search-C"], width=width, color=COLORS["orange"], label="Search-C")
        label_bars(ax, bars_u)
        label_bars(ax, bars_c)
        ax.set_xticks(x)
        ax.set_xticklabels(pivot.index)
        ax.set_ylabel("High-confidence count")
        ax.set_title("Panel A2. Peptide and PSM depth in Search-U and Search-C")
        ax.legend(frameon=False)
        ax.set_ylim(0, max(pivot.max()) * 1.18)
        hide_top_right(ax)
    else:
        stem = fallback.replace(".plot_data.tsv", "")
        data = read_tsv(table_dir, fallback)
        write_plot_data(data, out_dir, stem)
        fig, ax = plt.subplots(figsize=(4.8, 3.6))
        bars = ax.bar(range(len(data)), data["count"], color=[COLORS["cyan"], COLORS["blue"]])
        label_bars(ax, bars)
        ax.set_xticks(range(len(data)))
        ax.set_xticklabels(wrap_labels(data["metric"], width=14))
        ax.set_ylabel("Count")
        ax.set_title("Panel A2. Search-U peptide / PSM depth")
        hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_B1(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_B1_uniprot_accession_detection_overlap"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(5.0, 4.1))
    ax.pie(
        data["count"],
        labels=data["category"],
        autopct=autopct(data["count"]),
        startangle=90,
        colors=[COLORS["green"], COLORS["blue"], COLORS["yellow"]][: len(data)],
    )
    ax.set_title("Panel B1. UniProt accession detection overlap")
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_B2(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_B2_uniprot_master_status_transition"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(6.8, 3.8))
    bars = ax.barh(data["transition"], data["count"], color=COLORS["blue"])
    ax.bar_label(bars, labels=[f"{int(x):,}" for x in data["count"]], fontsize=8.5)
    ax.set_xlabel("UniProt accessions")
    ax.set_title("Panel B2. Master-status transition of UniProt accessions")
    ax.invert_yaxis()
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_B3(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_B3_searchC_group_context_for_searchU_accessions"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    if "legend_label" not in data.columns:
        total = float(data["count"].sum())
        label_col = "label" if "label" in data.columns else "context_category"
        data["percent"] = data["count"] / total * 100 if total else 0
        data["legend_label"] = data.apply(
            lambda r: f"{r[label_col]}: {int(r['count']):,} ({float(r['percent']):.1f}%)",
            axis=1,
        )
    palette = [COLORS["green"], COLORS["yellow"], COLORS["cyan"], COLORS["gray"], COLORS["red"]]
    data["color"] = palette[: len(data)]
    plot = data[data["count"] > 0].copy()

    fig, ax = plt.subplots(figsize=(7.4, 4.3))
    ax.pie(
        plot["count"],
        labels=None,
        startangle=90,
        colors=plot["color"],
        wedgeprops={"width": 0.42, "edgecolor": "white"},
    )
    handles = [Patch(facecolor=r["color"], edgecolor="none") for _, r in data.iterrows()]
    ax.legend(handles, data["legend_label"], loc="center left", bbox_to_anchor=(1.02, 0.5), frameon=False)
    ax.set_title("Panel B3. Search-C group context of Search-U UniProt accessions")
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_C(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_C_PD_mapping_peptide_class_donut"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(5.1, 4.1))
    ax.pie(
        data["count"],
        labels=data["pd_mapping_peptide_class"],
        autopct=autopct(data["count"]),
        startangle=90,
        colors=[COLORS["blue"], COLORS["green"], COLORS["purple"]][: len(data)],
        wedgeprops={"width": 0.42, "edgecolor": "white"},
    )
    ax.set_title("Panel C. PD mapping-only peptide class composition")
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_D(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_D_database_inflation"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)
    value_col = "fold_change_relative_to_uniprot" if "fold_change_relative_to_uniprot" in data.columns else "ratio"

    fig, ax = plt.subplots(figsize=(6.5, 3.9))
    x = np.arange(len(data))
    bars = ax.bar(x, data[value_col], color=[COLORS["red"], COLORS["yellow"]][: len(data)])
    if float(data[value_col].max()) > 20:
        ax.set_yscale("log")
        ax.set_ylabel("Fold change relative to UniProt (log10 scale)")
        ax.set_ylim(1, float(data[value_col].max()) * 1.7)
    else:
        ax.set_ylabel("Ratio vs UniProt")
        ax.set_ylim(0, float(data[value_col].max()) * 1.2)
    for bar in bars:
        height = float(bar.get_height())
        ax.text(bar.get_x() + bar.get_width() / 2, height * 1.08, f"{height:.2f}-fold", ha="center", va="bottom", fontsize=9)
    ax.set_xticks(x)
    ax.set_xticklabels(wrap_labels(data["metric"], width=18))
    ax.set_title("Panel D. Database inflation relative to UniProt canonical database")
    fig.text(
        0.5,
        0.01,
        "FASTA digestion is used only for database inflation, not for peptide evidence classification.",
        ha="center",
        fontsize=8,
    )
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_E(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_E_searchU_overlap_validation_predicted_only"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(6.3, 3.8))
    bars = ax.bar(range(len(data)), data["count"], color=[COLORS["gray"], COLORS["blue"], COLORS["red"]][: len(data)])
    for bar, pct in zip(bars, data["percent_of_5127"]):
        height = float(bar.get_height())
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            height + max(data["count"]) * 0.02,
            f"{int(height):,}\n{float(pct):.1f}%",
            ha="center",
            va="bottom",
            fontsize=8.5,
        )
    ax.set_xticks(range(len(data)))
    ax.set_xticklabels(wrap_labels(data["category"], width=16))
    ax.set_ylabel("Predicted master groups")
    ax.set_title("Panel E. Search-U overlap validation for predicted-only peptides")
    ax.set_ylim(0, max(data["count"]) * 1.18)
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_F(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_F_claim_strength_partition"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    order = [
        "Conservative predicted-protein candidates",
        "Weak predicted-only peptide-supported candidates",
        "Parsimony-sensitive / ambiguous groups",
    ]
    data = data[data["claim_strength_category"].isin(order)].copy()
    data["claim_strength_category"] = pd.Categorical(data["claim_strength_category"], categories=order, ordered=True)
    data = data.sort_values("claim_strength_category")
    if "legend_label" not in data.columns:
        data["legend_label"] = data.apply(
            lambda r: f"{r['claim_strength_category']}: {int(r['count']):,} ({float(r['percent_of_5127_predicted_master_groups']):.1f}%)",
            axis=1,
        )

    criteria_path = table_dir / "claim_strength_partition_criteria_short.tsv"
    criteria_map = {}
    if criteria_path.exists():
        criteria = pd.read_csv(criteria_path, sep="\t")
        criteria_map = dict(zip(criteria["claim_strength_category"], criteria["short_criterion"]))

    fig = plt.figure(figsize=(10.9, 4.8))
    gs = GridSpec(1, 2, width_ratios=[1.02, 1.35], figure=fig)
    ax = fig.add_subplot(gs[0, 0])
    text_ax = fig.add_subplot(gs[0, 1])
    colors = [COLORS["green"], COLORS["yellow"], COLORS["purple"]]
    ax.pie(data["count"], labels=None, startangle=90, colors=colors, wedgeprops={"width": 0.42, "edgecolor": "white"})
    ax.text(0, 0, f"{int(data['count'].sum()):,}\nmain-display groups", ha="center", va="center", fontsize=9)
    handles = [Patch(facecolor=c, edgecolor="none") for c in colors]
    ax.legend(handles, data["legend_label"], loc="lower center", bbox_to_anchor=(0.5, -0.23), frameon=False)
    ax.set_title("Panel F. Claim-strength partition of Search-C predicted master groups", pad=12)

    text_ax.axis("off")
    lines = ["Classification criteria"]
    fallback = {
        order[0]: "PD mapping-based predicted-only peptide support, absent from Search-U, with >=2 predicted-only peptides or one peptide plus stronger support.",
        order[1]: "PD mapping-based predicted-only peptide support, absent from Search-U, but weaker supporting evidence.",
        order[2]: "Mixed, shared, UniProt-explainable, or otherwise parsimony-sensitive support.",
    }
    for category in order:
        lines.extend(["", category + ":", textwrap.fill(criteria_map.get(category, fallback[category]), width=58)])
    lines.extend(["", "QC-excluded groups are omitted from this display and retained in QC tables."])
    text_ax.text(
        0.02,
        0.98,
        "\n".join(lines),
        ha="left",
        va="top",
        fontsize=8.5,
        linespacing=1.18,
        bbox={"boxstyle": "round,pad=0.45", "facecolor": "#F7F7F7", "edgecolor": "#CCCCCC"},
    )
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_G(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_G_qvalue_retention_predicted_only_supported"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    fig, ax = plt.subplots(figsize=(5.2, 4.1))
    ax.pie(
        data["count"],
        labels=data["label"],
        autopct=autopct(data["count"]),
        startangle=90,
        colors=[COLORS["green"], COLORS["cyan"], COLORS["yellow"], COLORS["gray"]][: len(data)],
    )
    ax.set_title("Panel G. q<=0.01 retention of predicted-only-supported groups")
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_H(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    preferred = "FigS_H_groupInfo_based_recurrence_SearchU_vs_SearchC.plot_data.tsv"
    fallback = "FigS_H_groupInfo_based_tissue_recurrence.plot_data.tsv"
    if (table_dir / preferred).exists():
        stem = preferred.replace(".plot_data.tsv", "")
        data = read_tsv(table_dir, preferred)
        write_plot_data(data, out_dir, stem)
        x = np.arange(len(data))
        width = 0.38
        fig, ax = plt.subplots(figsize=(12.0, 4.6))
        ax.bar(x - width / 2, data["SearchU_protein_groups"], width=width, color=COLORS["blue"], label="Search-U protein groups")
        ax.bar(x + width / 2, data["SearchC_uniprot_master_groups"], width=width, color=COLORS["green"], label="Search-C UniProt master groups")
        ax.bar(
            x + width / 2,
            data["SearchC_predicted_master_groups"],
            width=width,
            bottom=data["SearchC_uniprot_master_groups"],
            color=COLORS["purple"],
            label="Search-C predicted master groups",
        )
        ax.set_xticks(x)
        ax.set_xticklabels(data["n_groups_detected"].astype(int))
        ax.set_xlabel("Number of groupInfo-defined groups detected")
        ax.set_ylabel("Protein groups / master groups")
        ax.set_title("Panel H. GroupInfo-defined recurrence in Search-U and Search-C")
        ax.legend(frameon=False, ncol=3, loc="upper right")
        ax.margins(x=0.01)
        hide_top_right(ax)
    else:
        stem = fallback.replace(".plot_data.tsv", "")
        data = read_tsv(table_dir, fallback)
        write_plot_data(data, out_dir, stem)
        fig, ax = plt.subplots(figsize=(7.3, 3.8))
        ax.bar(data["n_groups_detected"], data["predicted_master_groups"], color=COLORS["blue"])
        ax.set_xticks(range(1, int(data["n_groups_detected"].max()) + 1, 2))
        ax.set_xlabel("groupInfo-defined groups detected")
        ax.set_ylabel("Predicted master groups")
        ax.set_title("Panel H. Tissue/group recurrence of Search-C predicted master groups")
        hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_I(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_I_short_orf_claim_strength_by_length_bin"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    cols = [
        "Conservative predicted-protein candidates",
        "Weak predicted-only peptide-supported candidates",
        "Parsimony-sensitive / ambiguous groups",
    ]
    labels = ["Conservative", "Weak", "Ambiguous"]
    colors = [COLORS["green"], COLORS["yellow"], COLORS["purple"]]
    x = np.arange(len(data))
    bottoms = np.zeros(len(data))
    fig, ax = plt.subplots(figsize=(7.2, 4.0))
    for col, label, color in zip(cols, labels, colors):
        vals = data[col].astype(float).to_numpy()
        ax.bar(x, vals, bottom=bottoms, label=label, color=color)
        bottoms += vals
    ax.set_xticks(x)
    ax.set_xticklabels(data["plot_bin"] if "plot_bin" in data.columns else data["length_bin"])
    ax.set_ylabel("Predicted master groups")
    ax.set_title("Panel I. Claim strength by predicted protein length")
    ax.legend(frameon=False)
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


def plot_panel_J(table_dir: Path, out_dir: Path, formats: list[str]) -> None:
    stem = "FigS_J_short_orf_qvalue_retention_by_length_bin"
    data = read_tsv(table_dir, f"{stem}.plot_data.tsv")
    write_plot_data(data, out_dir, stem)

    cols = [
        "Conservative retained q<=0.01",
        "Conservative not retained q<=0.01",
        "Weak retained q<=0.01",
        "Weak not retained q<=0.01",
    ]
    labels = ["Cons. retained", "Cons. not retained", "Weak retained", "Weak not retained"]
    colors = [COLORS["green"], COLORS["cyan"], COLORS["yellow"], COLORS["gray"]]
    x = np.arange(len(data))
    bottoms = np.zeros(len(data))
    fig, ax = plt.subplots(figsize=(7.4, 4.0))
    for col, label, color in zip(cols, labels, colors):
        vals = data[col].astype(float).to_numpy()
        ax.bar(x, vals, bottom=bottoms, label=label, color=color)
        bottoms += vals
    ax.set_xticks(x)
    ax.set_xticklabels(data["plot_bin"] if "plot_bin" in data.columns else data["length_bin"])
    ax.set_ylabel("Predicted-only-supported groups")
    ax.set_title("Panel J. q<=0.01 retention by predicted protein length")
    ax.legend(frameon=False, ncol=2)
    hide_top_right(ax)
    save_figure(fig, out_dir, stem, formats)
    plt.close(fig)


PANELS = {
    'S20C': (plot_panel_A, 'FigS_A_protein_denominator_clarification.plot_data.tsv'),
    'S20D': (plot_panel_B1, 'FigS_B1_uniprot_accession_detection_overlap.plot_data.tsv'),
    'S20E': (plot_panel_B2, 'FigS_B2_uniprot_master_status_transition.plot_data.tsv'),
    'S20F': (plot_panel_B3, 'FigS_B3_searchC_group_context_for_searchU_accessions.plot_data.tsv'),
    'S20G': (plot_panel_C, 'FigS_C_PD_mapping_peptide_class_donut.plot_data.tsv'),
    'S20H': (plot_panel_E, 'FigS_E_searchU_overlap_validation_predicted_only.plot_data.tsv'),
    'S20I': (plot_panel_F, 'FigS_F_claim_strength_partition.plot_data.tsv'),
    'S20J': (plot_panel_G, 'FigS_G_qvalue_retention_predicted_only_supported.plot_data.tsv'),
    'S20K': (plot_panel_H, 'FigS_H_groupInfo_based_recurrence_SearchU_vs_SearchC.plot_data.tsv'),
    'S20L': (plot_panel_I, 'FigS_I_short_orf_claim_strength_by_length_bin.plot_data.tsv'),
    'S20M': (plot_panel_J, 'FigS_J_short_orf_qvalue_retention_by_length_bin.plot_data.tsv'),
    'database-inflation-qc': (plot_panel_D, 'FigS_D_database_inflation.plot_data.tsv'),
    'archived-search-depth': (plot_panel_A2, 'FigS_A2_searchU_vs_searchC_peptide_PSM_depth.plot_data.tsv'),
}


def main() -> None:
    parser = argparse.ArgumentParser(description="Render selected S20 panels from named saved plot tables.")
    parser.add_argument("--table-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--panel", choices=PANELS, action="append", required=True)
    parser.add_argument("--formats", default="pdf", help="Comma-separated output formats.")
    args = parser.parse_args()
    selected = [PANELS[name] for name in dict.fromkeys(args.panel)]
    required = {filename for _, filename in selected}
    if "S20I" in args.panel:
        required.add("claim_strength_partition_criteria_short.tsv")
    missing = sorted(filename for filename in required if not (args.table_dir / filename).is_file())
    if missing:
        parser.error(f"Missing archived plot data: {', '.join(missing)}")
    formats = parse_formats(args.formats)
    args.out_dir.mkdir(parents=True, exist_ok=False)
    configure_matplotlib()
    for render, _ in selected:
        render(args.table_dir, args.out_dir, formats)


if __name__ == "__main__":
    main()
