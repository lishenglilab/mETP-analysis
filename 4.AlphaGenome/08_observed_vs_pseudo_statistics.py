#!/usr/bin/env python3
"""Compare observed DRS junction scores against matched pseudo-junctions.

Purpose:
  Run paired observed-vs-pseudo statistics, compute pseudo-background
  thresholds, assign junction support classes, and run event-level sensitivity
  checks for finalized AlphaGenome score tables.

Required inputs:
  --analysis-dir containing scores/drs_junction_alphagenome_scores.tsv,
  scores/pseudo_junction_alphagenome_scores.tsv, and
  background/matched_pseudo_junction_summary.json.

Main outputs:
  observed_junction_support_classes.tsv,
  observed_vs_pseudo_paired_scores.tsv, paired_wilcoxon_results.tsv,
  pseudo_background_thresholds.json, support_class_summary.tsv,
  script08_statistics_summary.json, event_level_paired_scores.tsv, and
  related stratified/statistical tables in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only analyzes saved local
  observed and pseudo AlphaGenome score tables.

Primary: paired Wilcoxon signed-rank with rank-biserial effect size.
Supplementary: unpaired Mann-Whitney with Cliff's delta.
Support classification with pseudo-background thresholds.
Event-level sensitivity analysis.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def paired_rank_biserial(observed: np.ndarray, pseudo: np.ndarray) -> float:
    """Paired rank-biserial correlation: (W+ - W-) / (W+ + W-)."""
    d = observed - pseudo
    nonzero = d != 0
    if nonzero.sum() < 2:
        return np.nan
    d_nz = d[nonzero]
    ranks = stats.rankdata(np.abs(d_nz))
    W_plus = ranks[d_nz > 0].sum()
    W_minus = ranks[d_nz < 0].sum()
    if W_plus + W_minus == 0:
        return np.nan
    return (W_plus - W_minus) / (W_plus + W_minus)


def compute_cliffs_delta(x_obs: np.ndarray, x_pseudo: np.ndarray) -> float:
    U = stats.mannwhitneyu(x_obs, x_pseudo, alternative="two-sided").statistic
    n1, n2 = len(x_obs), len(x_pseudo)
    return 2 * U / (n1 * n2) - 1


def run_paired_test(obs_vals: np.ndarray, pseudo_medians: np.ndarray) -> dict:
    """Run paired Wilcoxon test and return statistics."""
    n = len(obs_vals)
    d = obs_vals - pseudo_medians
    nonzero = d != 0
    n_nonzero = int(nonzero.sum())
    n_zero = n - n_nonzero

    result = {
        "n_pairs_total": n,
        "n_pairs_nonzero": n_nonzero,
        "n_zero_differences": n_zero,
        "fraction_zero_differences": n_zero / max(n, 1),
        "observed_median": float(np.median(obs_vals)),
        "pseudo_median": float(np.median(pseudo_medians)),
        "median_difference": float(np.median(d)),
        "observed_mean": float(np.mean(obs_vals)),
        "pseudo_mean": float(np.mean(pseudo_medians)),
        "mean_difference": float(np.mean(d)),
        "fraction_observed_greater_than_pseudo": float((d > 0).mean()),
        "fraction_equal": float((d == 0).mean()),
        "fraction_observed_less_than_pseudo": float((d < 0).mean()),
    }

    if n_nonzero >= 5:
        w_res = stats.wilcoxon(d[nonzero], zero_method="wilcox")
        result["wilcoxon_statistic"] = float(w_res.statistic)
        result["p_value"] = float(w_res.pvalue)
        result["paired_rank_biserial"] = paired_rank_biserial(obs_vals, pseudo_medians)
    else:
        result["wilcoxon_statistic"] = np.nan
        result["p_value"] = np.nan
        result["paired_rank_biserial"] = np.nan
        result["underpowered"] = True

    return result


def run_stratified_tests(paired_df: pd.DataFrame, group_col: str, metrics: list[str]) -> pd.DataFrame:
    """Run paired tests stratified by a grouping column."""
    rows = []
    for gval, group in paired_df.groupby(group_col, dropna=False):
        gname = str(gval) if not pd.isna(gval) else "NA"
        for metric in metrics:
            obs_col = f"observed_{metric}"
            pseudo_col = f"pseudo_median_{metric}"
            if obs_col not in group.columns or pseudo_col not in group.columns:
                continue
            valid = group[[obs_col, pseudo_col]].dropna()
            if len(valid) < 5:
                continue
            res = run_paired_test(valid[obs_col].values, valid[pseudo_col].values)
            res["analysis_level"] = "junction"
            res["stratum_type"] = group_col
            res["stratum"] = gname
            res["metric"] = metric
            res["n_pairs_total"] = len(valid)
            res["underpowered"] = len(valid) < 30
            if res["underpowered"]:
                res["p_value"] = np.nan
            rows.append(res)
    return pd.DataFrame(rows)


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Observed-vs-pseudo AlphaGenome support statistics")
    parser.add_argument(
        "--analysis-dir",
        required=True,
        type=Path,
        help="Analysis directory containing scores/ and background/ inputs",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=None,
        help="Output directory for statistics files; defaults to ANALYSIS_DIR/statistics",
    )
    args = parser.parse_args(argv)

    base = args.analysis_dir
    outdir = args.outdir if args.outdir is not None else base / "statistics"
    outdir.mkdir(parents=True, exist_ok=False)

    obs_path = base / "scores/drs_junction_alphagenome_scores.tsv"
    pseudo_path = base / "scores/pseudo_junction_alphagenome_scores.tsv"
    mp_summary_path = base / "background/matched_pseudo_junction_summary.json"

    # ── Pre-run gates ──
    log_time("Pre-run gates...")
    obs = pd.read_csv(obs_path, sep="\t")
    pseudo = pd.read_csv(pseudo_path, sep="\t")

    n_obs = len(obs)
    n_pseudo = len(pseudo)
    log_time(f"Observed: {n_obs}, Pseudo: {n_pseudo}")

    gates = {
        "n_observed == 846313": n_obs == 846313,
        "n_pseudo == 4231565": n_pseudo == 4231565,
        "junction_id unique": obs["junction_id"].is_unique,
        "pseudo_junction_id unique": pseudo["pseudo_junction_id"].is_unique,
        "matched_junction_id in pseudo": "matched_junction_id" in pseudo.columns,
    }
    for g, v in gates.items():
        if not v:
            log_time(f"GATE FAIL: {g}")
            return 1
    log_time("All gates pass.")

    # Compute per-observed pseudo counts
    per_obs = pseudo.groupby("matched_junction_id").size()

    # ── Hard gate: complete pairing ──
    if not (per_obs == 5).all() or len(per_obs) != len(obs):
        log_time(f"GATE FAIL: not all observed have 5 pseudo rows. per_obs dist: {per_obs.value_counts().to_dict()}")
        return 1
    n_full5 = int((per_obs == 5).sum())
    log_time(f"Observed with full 5 pseudo: {n_full5} / {len(per_obs)}")

    # ── Build paired table ──
    log_time("Building paired observed-vs-pseudo table...")
    metrics = [
        "alpha_junction_score_max_zero_imputed",
        "site_score_min_pm1bp",
        "donor_site_score_max_pm1bp",
        "acceptor_site_score_max_pm1bp",
        "site_score_mean_pm1bp",
    ]

    # Pseudo median per observed junction
    pseudo_med = pseudo.groupby("matched_junction_id")[metrics].median().reset_index()
    pseudo_med.columns = ["matched_junction_id"] + [f"pseudo_median_{m}" for m in metrics]

    # Pseudo exact match stats per observed
    pseudo_em = pseudo.groupby("matched_junction_id").agg(
        pseudo_exact_match_any=("alpha_junction_exact_match", "any"),
        pseudo_exact_match_count=("alpha_junction_exact_match", "sum"),
        pseudo_exact_match_fraction=("alpha_junction_exact_match", "mean"),
        n_pseudo=("pseudo_junction_id", "size"),
    ).reset_index()

    # Merge
    paired = obs.rename(columns={m: f"observed_{m}" for m in metrics}).merge(
        pseudo_med, left_on="junction_id", right_on="matched_junction_id", how="inner"
    ).merge(pseudo_em, left_on="junction_id", right_on="matched_junction_id", how="inner")

    paired["n_pseudo_used_for_pairing"] = paired["n_pseudo"]
    paired.to_csv(outdir / "observed_vs_pseudo_paired_scores.tsv", sep="\t", index=False)
    log_time(f"Paired table: {len(paired)} rows")

    # ── All-tests combined results for BH correction ──
    all_test_results = []

    # ── Primary: all junctions ──
    log_time("Primary paired Wilcoxon tests...")
    for metric in metrics:
        oc, pc = f"observed_{metric}", f"pseudo_median_{metric}"
        valid = paired[[oc, pc]].dropna()
        if len(valid) < 5:
            continue
        res = run_paired_test(valid[oc].values, valid[pc].values)
        res.update({"analysis_level": "junction", "stratum_type": "all", "stratum": "all", "metric": metric})
        all_test_results.append(res)

    # ── Stratified: event_type ──
    et_results = run_stratified_tests(paired, "event_type", metrics)
    all_test_results.extend(et_results.to_dict("records"))

    # ── Stratified: event_junction_source ──
    if "event_junction_source" in paired.columns:
        src_results = run_stratified_tests(paired, "event_junction_source", metrics)
        all_test_results.extend(src_results.to_dict("records"))

    # ── Stratified: junction_annotation_class ──
    if "junction_annotation_class" in paired.columns:
        ann_results = run_stratified_tests(paired, "junction_annotation_class", metrics)
        all_test_results.extend(ann_results.to_dict("records"))

    # ── Stratified: length_bin_status ──
    pseudo_bin = pseudo.groupby("matched_junction_id").agg(
        any_adjacent=("length_bin_match_status", lambda x: (x == "adjacent").any()),
    ).reset_index() if "length_bin_match_status" in pseudo.columns else None
    if pseudo_bin is not None:
        paired_wb = paired.merge(pseudo_bin, left_on="junction_id", right_on="matched_junction_id", how="left")
        paired_wb["pseudo_bin_stratum"] = paired_wb["any_adjacent"].apply(
            lambda x: "exact_bin_only" if not x else "adjacent_bin_involved")
        bin_results = run_stratified_tests(paired_wb, "pseudo_bin_stratum", metrics)
        all_test_results.extend(bin_results.to_dict("records"))

    results_df = pd.DataFrame(all_test_results)
    log_time(f"Junction-level tests before BH: {len(results_df)} rows")

    # ── Supplementary: unpaired Mann-Whitney ──
    log_time("Supplementary unpaired Mann-Whitney...")
    supp_rows = []
    for metric in metrics:
        ov = obs[metric].dropna().values
        pv = pseudo[metric].dropna().values
        if len(ov) < 5 or len(pv) < 5:
            continue
        mw = stats.mannwhitneyu(ov, pv, alternative="two-sided")
        cd = compute_cliffs_delta(ov, pv)
        supp_rows.append({
            "metric": metric,
            "n_observed": len(ov), "n_pseudo": len(pv),
            "observed_median": float(np.median(ov)), "pseudo_median": float(np.median(pv)),
            "mannwhitney_U": float(mw.statistic), "p_value": float(mw.pvalue),
            "cliffs_delta": cd,
        })
    supp_df = pd.DataFrame(supp_rows)
    supp_df.to_csv(outdir / "supplementary_unpaired_mannwhitney_results.tsv", sep="\t", index=False)

    # ── Thresholds ──
    log_time("Computing pseudo-background thresholds...")
    thresholds = {
        "T_junction_95": float(np.percentile(pseudo["alpha_junction_score_max_zero_imputed"].dropna(), 95)),
        "T_junction_99": float(np.percentile(pseudo["alpha_junction_score_max_zero_imputed"].dropna(), 99)),
        "T_site_95": float(np.percentile(pseudo["site_score_min_pm1bp"].dropna(), 95)),
        "T_site_99": float(np.percentile(pseudo["site_score_min_pm1bp"].dropna(), 99)),
        "T_donor_site_95": float(np.percentile(pseudo["donor_site_score_max_pm1bp"].dropna(), 95)),
        "T_donor_site_99": float(np.percentile(pseudo["donor_site_score_max_pm1bp"].dropna(), 99)),
        "T_acceptor_site_95": float(np.percentile(pseudo["acceptor_site_score_max_pm1bp"].dropna(), 95)),
        "T_acceptor_site_99": float(np.percentile(pseudo["acceptor_site_score_max_pm1bp"].dropna(), 99)),
    }
    thresholds["T_junction_95_is_zero"] = thresholds["T_junction_95"] == 0
    thresholds["T_junction_99_is_zero"] = thresholds["T_junction_99"] == 0
    thresholds["pseudo_junction_zero_score_fraction"] = float((pseudo["alpha_junction_score_max_zero_imputed"] == 0).mean())
    thresholds["observed_junction_zero_score_fraction"] = float((obs["alpha_junction_score_max_zero_imputed"] == 0).mean())
    thresholds["threshold_interpretation"] = (
        "T_junction_95 = 0 indicates matched pseudo-junction background is almost never predicted "
        "as an AlphaGenome splice junction. Junction support classes primarily reflect AlphaGenome-"
        "predicted junction presence / exact match, rather than a graded nonzero score threshold."
    )

    with open(outdir / "pseudo_background_thresholds.json", "w") as fh:
        json.dump(thresholds, fh, indent=2, default=str)

    # ── Support class classification ──
    log_time("Support class classification...")
    T_j95 = thresholds["T_junction_95"]
    T_s95 = thresholds["T_site_95"]

    classes = []
    for _, r in obs.iterrows():
        exact = bool(r["alpha_junction_exact_match"])
        j_score = float(r.get("alpha_junction_score_max_zero_imputed", 0))
        s_score = float(r.get("site_score_min_pm1bp", np.nan))
        if pd.isna(s_score):
            s_score = -np.inf

        # Priority: A > B > C > D (T_junction_95 may be 0, so exact match + nonzero is effectively A)
        # Priority A > B > C > D
        if exact and j_score > T_j95 and s_score > T_s95:
            classes.append("A")
        elif exact and j_score > T_j95:
            classes.append("B")
        elif s_score > T_s95:
            classes.append("C")
        else:
            classes.append("D")

    obs_sc = obs.copy()
    obs_sc["support_class"] = classes
    obs_sc[["junction_id", "event_id", "event_type", "event_junction_source",
             "alpha_junction_exact_match", "alpha_junction_score_max_zero_imputed",
             "site_score_min_pm1bp", "support_class"]].to_csv(
        outdir / "observed_junction_support_classes.tsv", sep="\t", index=False)

    # Class summary
    sc_summary = obs_sc.groupby("support_class").agg(
        n_junctions=("junction_id", "size"),
        fraction=("junction_id", lambda x: len(x) / len(obs_sc)),
        exact_match_rate=("alpha_junction_exact_match", "mean"),
        median_junc=("alpha_junction_score_max_zero_imputed", "median"),
        median_site=("site_score_min_pm1bp", "median"),
    ).reset_index()
    sc_summary.to_csv(outdir / "support_class_summary.tsv", sep="\t", index=False)

    # Stratified support class
    for col in ["event_type", "event_junction_source", "junction_annotation_class"]:
        if col in obs_sc.columns:
            st = obs_sc.groupby([col, "support_class"]).size().unstack(fill_value=0)
            st.to_csv(outdir / f"support_class_by_{col}.tsv", sep="\t")

    # ── Junction-per-event diagnostics ──
    log_time("Junction-per-event diagnostics...")
    jpe = obs.groupby("event_id").size()
    jpe_stats = {
        "n_events": int(len(jpe)),
        "min": int(jpe.min()), "median": float(jpe.median()), "mean": float(jpe.mean()),
        "q90": float(jpe.quantile(0.90)), "q95": float(jpe.quantile(0.95)),
        "q99": float(jpe.quantile(0.99)), "max": int(jpe.max()),
        "n_gt_10": int((jpe > 10).sum()), "n_gt_20": int((jpe > 20).sum()),
        "n_gt_50": int((jpe > 50).sum()),
    }

    jpe_rows = [{"stratum_type": "all", "stratum": "all", **jpe_stats}]
    for col in ["event_type", "event_junction_source", "junction_annotation_class"]:
        if col in obs.columns:
            for gval, grp in obs.groupby(col):
                jg = grp.groupby("event_id").size()
                if len(jg) > 0:
                    jpe_rows.append({
                        "stratum_type": col, "stratum": str(gval),
                        "n_events": int(len(jg)), "min": int(jg.min()),
                        "median": float(jg.median()), "mean": float(jg.mean()),
                        "q90": float(jg.quantile(0.90)), "q95": float(jg.quantile(0.95)),
                        "q99": float(jg.quantile(0.99)), "max": int(jg.max()),
                        "n_gt_10": int((jg > 10).sum()), "n_gt_20": int((jg > 20).sum()),
                        "n_gt_50": int((jg > 50).sum()),
                    })
    pd.DataFrame(jpe_rows).to_csv(outdir / "junctions_per_event_summary.tsv", sep="\t", index=False)

    # ── Event-level sensitivity ──
    log_time("Event-level sensitivity analysis...")
    # Per observed junction: pseudo median scores
    pmed = pseudo.groupby("matched_junction_id")[["alpha_junction_score_max_zero_imputed", "site_score_min_pm1bp"]].median()
    pmed.columns = ["pseudo_median_junc", "pseudo_median_site"]
    obs_e = obs.merge(pmed, left_on="junction_id", right_index=True, how="left")

    # Aggregate per event
    ev = obs_e.groupby("event_id").agg(
        event_observed_junction_score=("alpha_junction_score_max_zero_imputed", "max"),
        event_pseudo_junction_score=("pseudo_median_junc", "max"),
        event_observed_site_score=("site_score_min_pm1bp", "min"),
        event_pseudo_site_score=("pseudo_median_site", "min"),
        event_type=("event_type", "first"),
        n_junctions=("junction_id", "size"),
    ).reset_index()

    ev.to_csv(outdir / "event_level_paired_scores.tsv", sep="\t", index=False)

    ev_metrics = [
        ("event_observed_junction_score", "event_pseudo_junction_score", "junction_score_max"),
        ("event_observed_site_score", "event_pseudo_site_score", "site_score_min"),
    ]

    ev_results = []
    for oc, pc, mname in ev_metrics:
        valid = ev[[oc, pc]].dropna()
        if len(valid) < 5:
            continue
        res = run_paired_test(valid[oc].values, valid[pc].values)
        res.update({"analysis_level": "event", "stratum_type": "all", "stratum": "all", "metric": mname})
        ev_results.append(res)

        # Strata
        for gval, grp in ev.groupby("event_type"):
            v = grp[[oc, pc]].dropna()
            if len(v) >= 5:
                sr = run_paired_test(v[oc].values, v[pc].values)
                sr.update({"analysis_level": "event", "stratum_type": "event_type", "stratum": str(gval), "metric": mname})
                ev_results.append(sr)

    ev_df = pd.DataFrame(ev_results)

    # ── Joint BH correction across junction-level + event-level ──
    combined = pd.concat([results_df, ev_df], ignore_index=True)
    all_p = combined["p_value"].values
    vp = ~np.isnan(all_p)
    if vp.sum() > 0:
        _, fdr_all, _, _ = multipletests(all_p[vp], method="fdr_bh")
        combined.loc[vp, "p_adj_BH"] = fdr_all
    else:
        combined["p_adj_BH"] = np.nan
    combined["wilcoxon_zero_method"] = "wilcox"

    # Split back
    results_df = combined.iloc[:len(results_df)].copy()
    ev_df = combined.iloc[len(results_df):].copy()

    results_df.to_csv(outdir / "paired_wilcoxon_results.tsv", sep="\t", index=False)
    log_time(f"Paired Wilcoxon results: {len(results_df)} rows")
    ev_df.to_csv(outdir / "event_level_wilcoxon_results.tsv", sep="\t", index=False)

    ev_summary = {
        "n_events_total": int(ev["event_id"].nunique()),
        "n_junctions_in_event_analysis": int(len(ev)),
        "aggregation_rationale": {
            "junction_score": "max across junctions per event (best-supported junction)",
            "site_score": "min across junctions per event (most conservative, requires all junctions to have site support)",
        },
    }
    with open(outdir / "event_level_statistics_summary.json", "w") as fh:
        json.dump(ev_summary, fh, indent=2, default=str)

    # ── Main summary ──
    # Extract key primary results
    primary_all = results_df[(results_df["stratum_type"] == "all") & (results_df["stratum"] == "all")]

    summary = {
        "n_observed_junctions": n_obs,
        "n_pseudo_junctions": n_pseudo,
        "n_observed_with_complete_5_pseudo": n_full5,
        "n_observed_with_zero_pseudo": int(len(per_obs) - n_full5),
        "n_observed_with_partial_pseudo": 0,
        "observed_exact_match_rate_reference": 0.9596,
        "pseudo_exact_match_rate_reference": float(pseudo["alpha_junction_exact_match"].mean()),
        "observed_minus_pseudo_exact_match_rate": 0.9596 - float(pseudo["alpha_junction_exact_match"].mean()),
        "pseudo_exact_match_warning": float(pseudo["alpha_junction_exact_match"].mean()) > 0.50,
        "wilcoxon_zero_method": "wilcox",
        "multiple_testing_scope": "joint_BH_across_junction_and_event_level_primary_paired_tests",
        "primary_effect_size": "paired_rank_biserial",
        "supplementary_effect_size": "cliffs_delta_for_unpaired_mannwhitney_only",
        "large_sample_interpretation_note": (
            "Because of the very large number of paired junctions (~846K), statistical significance "
            "is expected to be extremely strong. Biological interpretation is therefore based primarily "
            "on effect size and median difference rather than p-value alone."
        ),
        "threshold_interpretation_note": thresholds["threshold_interpretation"],
        "event_level_aggregation_rationale": ev_summary["aggregation_rationale"],
        "key_primary_results": {},
        "junction_per_event_stats": jpe_stats,
        "support_class_distribution": sc_summary.set_index("support_class")["n_junctions"].to_dict(),
    }

    for _, r in primary_all.iterrows():
        summary["key_primary_results"][r["metric"]] = {
            "observed_median": r["observed_median"],
            "pseudo_median": r["pseudo_median"],
            "median_difference": r["median_difference"],
            "paired_rank_biserial": r.get("paired_rank_biserial", np.nan),
            "p_value": r.get("p_value", np.nan),
            "p_adj_BH": r.get("p_adj_BH", np.nan),
        }

    with open(outdir / "script08_statistics_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)

    # ── README ──
    readme = f"""# Script 08: Observed-vs-Pseudo Statistical Analysis

## What was compared
{summary['n_observed_junctions']:,} DRS-observed splice junctions vs {summary['n_pseudo_junctions']:,} matched pseudo-junctions (5 per observed).

## Paired design
Each observed junction has exactly 5 matched pseudo-junctions (same gene body, strand, log10 length bin).
Pseudo median score is used as the per-junction background.

## Why pseudo background is clean
Pseudo exact match rate: {summary['pseudo_exact_match_rate_reference']:.2e}
Pseudo zero-score fraction: {thresholds['pseudo_junction_zero_score_fraction']:.4f}
Matched pseudo-junctions are almost never predicted as splice junctions by AlphaGenome.

## Effect size (primary: paired rank-biserial)
"""
    for m, d in summary["key_primary_results"].items():
        readme += f"- {m}: observed median={d['observed_median']:.4f}, pseudo median={d['pseudo_median']:.6f}, diff={d['median_difference']:.4f}, rank-biserial={d.get('paired_rank_biserial', 'NA')}\n"

    readme += f"""
## Support classes
- Class A (junction+sites): {summary['support_class_distribution'].get('A', 0):,}
- Class B (junction matched): {summary['support_class_distribution'].get('B', 0):,}
- Class C (site only): {summary['support_class_distribution'].get('C', 0):,}
- Class D (weak): {summary['support_class_distribution'].get('D', 0):,}

## P-values
{summary['large_sample_interpretation_note']}

## Threshold interpretation
{summary['threshold_interpretation_note']}

## Event-level sensitivity
{summary['event_level_aggregation_rationale']}

## Caveat
Script 03 uses transcript_symmetric_difference for SE/RI/MX/AF/AL event junction identification.
Some events have many transcript-derived junctions (max={jpe_stats['max']}, Q95={jpe_stats['q95']:.0f}).
Event-level sensitivity analysis mitigates junction-count dominance.
"""
    with open(outdir / "README_script08_observed_vs_pseudo_statistics.md", "w") as fh:
        fh.write(readme)

    log_time(f"Script 08 summary: {json.dumps(summary, indent=2)}")
    log_time("Script 08 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
