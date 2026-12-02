#!/usr/bin/env python3
"""
Plot Figure 1C as two side-by-side pie charts under the unified TPM.RDS cohort (n = 375,661).
"""
import argparse
from pathlib import Path
import math
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42
mpl.rcParams["svg.fonttype"] = "none"
mpl.rcParams["font.family"] = "sans-serif"
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans", "Liberation Sans"]


CATEGORY_ORDER = [
    "CAGE & active chromatin",
    "Only active chromatin",
    "Only CAGE",
    "None",
]

# Exact RGB colors extracted from Figures_R1.pdf Figure 1C
PALETTE = {
    "CAGE & active chromatin": "#BC0606",
    "Only active chromatin": "#D647F4",
    "Only CAGE": "#DBB30E",
    "None": "#0606C6",
}

INSIDE_TEXT_COLOR = {
    "CAGE & active chromatin": "#FFFFFF",
    "Only active chromatin": "#111111",
    "Only CAGE": "#111111",
    "None": "#FFFFFF",
}

# Custom callout coordinates (in pie data coordinates, radius = 1.0)
CALLOUT_POS = {
    "Annotated": {
        "Only CAGE": (-0.48, 1.24, "right"),
        "None": (0.30, 1.24, "left"),
    },
    "Unannotated": {
        "Only CAGE": (-0.68, 1.14, "right"),
        "None": (0.10, 1.24, "left"),
    },
}


def draw_pie_panel(ax, sub_df, title_label):
    sub_df = sub_df.set_index("category").loc[CATEGORY_ORDER].reset_index()
    counts = sub_df["count"].astype(int).tolist()
    pcts = sub_df["pct_2dp"].tolist()
    total_n = int(sub_df["group_total"].iloc[0])
    any_pct = str(sub_df["any_evidence_pct_2dp"].iloc[0])
    colors = [PALETTE[c] for c in CATEGORY_ORDER]

    wedges, _ = ax.pie(
        counts,
        colors=colors,
        startangle=90,
        counterclock=False,
        radius=1.0,
        wedgeprops={"edgecolor": "#FFFFFF", "linewidth": 1.1},
    )

    for wedge, cat, pct_str in zip(wedges, CATEGORY_ORDER, pcts):
        mid_deg = 0.5 * (wedge.theta1 + wedge.theta2)
        mid_rad = math.radians(mid_deg)
        span_deg = wedge.theta2 - wedge.theta1

        if span_deg >= 32.0:
            r_in = 0.50 if span_deg > 120.0 else 0.64
            x = r_in * math.cos(mid_rad)
            y = r_in * math.sin(mid_rad)
            ax.text(
                x,
                y,
                f"{pct_str}%",
                ha="center",
                va="center",
                fontsize=10.5,
                fontweight="bold",
                color=INSIDE_TEXT_COLOR[cat],
            )
        else:
            x_edge = 0.94 * math.cos(mid_rad)
            y_edge = 0.94 * math.sin(mid_rad)
            tx, ty, ha = CALLOUT_POS[title_label][cat]
            ax.annotate(
                f"{pct_str}%",
                xy=(x_edge, y_edge),
                xytext=(tx, ty),
                ha=ha,
                va="center",
                fontsize=9.5,
                fontweight="bold",
                color="#1A1A1A",
                arrowprops={
                    "arrowstyle": "-",
                    "color": "#444444",
                    "lw": 0.9,
                    "shrinkA": 0,
                    "shrinkB": 2,
                    "connectionstyle": "arc3,rad=0.0",
                },
            )

    ax.set_xlim(-1.28, 1.28)
    ax.set_ylim(-1.12, 1.38)
    ax.set_aspect("equal")
    ax.axis("off")

    ax.text(
        0.0,
        1.52,
        f"{title_label} transcripts (n = {total_n:,})",
        ha="center",
        va="bottom",
        fontsize=11.5,
        fontweight="bold",
        color="#111111",
    )
    ax.text(
        0.0,
        -1.10,
        f"CAGE or active chromatin: {any_pct}%",
        ha="center",
        va="top",
        fontsize=9.8,
        color="#333333",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    if not args.summary.is_file():
        parser.error("The unified Figure 1C summary TSV must exist.")
    df = pd.read_csv(
        args.summary,
        sep="\t",
        keep_default_na=False,
        dtype={"pct_2dp": str, "any_evidence_pct_2dp": str},
    )

    if (len(df) != 8 or df.duplicated(["group", "category"]).any()
            or set(df["group"]) != {"Annotated", "Unannotated"}
            or df["count"].sum() != 375661):
        parser.error("Expected the eight categories of the unified 375,661-model cohort.")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 4.5), gridspec_kw={"wspace": 0.08})

    draw_pie_panel(axes[0], df[df["group"] == "Annotated"], "Annotated")
    draw_pie_panel(axes[1], df[df["group"] == "Unannotated"], "Unannotated")

    handles = [
        Patch(facecolor=PALETTE[c], edgecolor="#FFFFFF", linewidth=0.8, label=c)
        for c in CATEGORY_ORDER
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.03),
        ncol=4,
        frameon=False,
        fontsize=9.5,
        handlelength=1.4,
        handleheight=1.0,
        columnspacing=1.5,
    )

    fig.subplots_adjust(left=0.03, right=0.97, top=0.84, bottom=0.14)

    for ext in ["pdf", "png", "svg"]:
        out_path = args.output_dir / f"Fig1C.{ext}"
        kwargs = {"dpi": 300} if ext == "png" else {}
        fig.savefig(out_path, bbox_inches="tight", pad_inches=0.12, **kwargs)
    plt.close(fig)
    print("Saved Fig1C.{pdf,png,svg}")


if __name__ == "__main__":
    main()
