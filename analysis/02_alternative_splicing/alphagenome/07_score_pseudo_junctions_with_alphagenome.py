#!/usr/bin/env python3
"""Score matched pseudo-junctions with saved AlphaGenome outputs.

Purpose:
  Apply the same strand-aware SPLICE_JUNCTIONS exact-match and SPLICE_SITES
  donor/acceptor scoring logic used for observed DRS junctions to the matched
  pseudo-junction background.

Required inputs:
  --pseudo-junctions from script 06 and --alphagenome-index from script 04.
  The compact index points to saved AlphaGenome task directories containing
  splice_junctions.* and splice_sites.* files.

Main outputs:
  pseudo_junction_alphagenome_scores.tsv and
  pseudo_junction_alphagenome_score_summary.json in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only reads saved local
  AlphaGenome SPLICE_JUNCTIONS and SPLICE_SITES outputs.

Strand-aware exact-match key. Multiprocessing support. Compact-index gate.
Same per-task lookup logic as Script 05 v4.
"""

from __future__ import annotations

import argparse
import json
import multiprocessing as mp
import sys
import time
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd

SITE_TRACK_MAPPING = {"donor+": 0, "acceptor+": 1, "donor-": 2, "acceptor-": 3}


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def load_npz_values(path: Path) -> np.ndarray:
    with np.load(path) as data:
        if "values" in data:
            return np.asarray(data["values"])
        return np.asarray(data[data.files[0]])


def get_site_score(sites, pos, track, window, width):
    r = {"site_score_exact": np.nan, f"site_score_max_pm{window}bp": np.nan,
         "boundary_clamped": False, "position_outside_interval": False}
    if pos < 0 or pos >= width:
        r["position_outside_interval"] = True
        return r
    r["site_score_exact"] = float(sites[pos, track])
    lo = max(0, pos - window)
    hi = min(width, pos + window + 1)
    if lo != pos - window or hi != pos + window + 1:
        r["boundary_clamped"] = True
    wv = sites[lo:hi, track]
    r[f"site_score_max_pm{window}bp"] = float(np.max(wv)) if len(wv) > 0 else np.nan
    return r


# ── Worker function (top-level) ──

def _pseudo_worker(args: dict) -> dict:
    chunk_items = args["chunk_items"]
    task_lookup = args["task_lookup"]
    locus_has_no_junc = args["locus_has_no_junc"]
    col_map = args["col_map"]  # column name mapping

    results = []
    local = {
        "n_exact": 0, "n_donor_outside": 0, "n_acceptor_outside": 0,
        "n_task_matched": 0, "n_task_missing": 0, "n_task_no_junc": 0,
        "n_junc_index_used": 0, "n_row_pos_fallback": 0, "n_invalid_junc_index": 0,
        "n_jvals_mismatch": 0,
    }
    errors = []

    cm = col_map
    for lid, pr_list in chunk_items:
        tk = task_lookup.get(lid)
        if tk is None:
            local["n_task_missing"] += 1
            for pr in pr_list:
                results.append(_blank_pseudo(pr))
            continue

        local["n_task_matched"] += 1
        if locus_has_no_junc.get(lid, False):
            local["n_task_no_junc"] += 1

        task_dir = Path(tk["task_dir"])
        a_start = tk["analysis_start_0based"]
        a_width = tk["analysis_width_bp"]
        task_strand = tk["strand"]
        task_chrom = tk["chrom"]

        try:
            junc_df = pd.read_csv(task_dir / "splice_junctions.junctions.tsv", sep="\t")
            n_task_juncs = len(junc_df)
        except Exception:
            for pr in pr_list:
                results.append(_blank_pseudo(pr))
            continue

        try:
            jvals = load_npz_values(task_dir / "splice_junctions.values.npz")
        except Exception:
            jvals = None

        if jvals is not None and jvals.shape[0] != n_task_juncs:
            local["n_jvals_mismatch"] += 1
            errors.append({"locus_id": lid, "error": f"jvals rows {jvals.shape[0]} != juncs rows {n_task_juncs}"})
            for pr in pr_list:
                results.append(_blank_pseudo(pr))
            continue

        has_no_juncs = n_task_juncs == 0
        has_genomic = "genomic_start_0based" in junc_df.columns

        junc_map: dict[tuple, int] = {}
        if not has_no_juncs:
            if has_genomic:
                gs = junc_df["genomic_start_0based"].astype(int).values
                ge = junc_df["genomic_end_0based"].astype(int).values
            else:
                rs_v = junc_df["relative_start"].astype(int).values
                re_v = junc_df["relative_end"].astype(int).values
                gs = a_start + rs_v
                ge = a_start + re_v

            if "chromosome" in junc_df.columns:
                junc_chroms = junc_df["chromosome"].fillna("").astype(str).values
            else:
                junc_chroms = np.array([task_chrom] * n_task_juncs)
            if "strand" in junc_df.columns:
                junc_strands = junc_df["strand"].fillna("").astype(str).values
            else:
                junc_strands = np.array([task_strand] * n_task_juncs)

            if "junction_index" in junc_df.columns:
                ji_vals = junc_df["junction_index"].astype(int).values
                if ji_vals.min() >= 0 and ji_vals.max() < (jvals.shape[0] if jvals is not None else n_task_juncs):
                    local["n_junc_index_used"] += 1
                    junc_indices = ji_vals
                else:
                    local["n_invalid_junc_index"] += 1
                    local["n_row_pos_fallback"] += 1
                    junc_indices = np.arange(n_task_juncs)
            else:
                local["n_row_pos_fallback"] += 1
                junc_indices = np.arange(n_task_juncs)

            for i in range(n_task_juncs):
                ch = junc_chroms[i] if junc_chroms[i] else task_chrom
                st = junc_strands[i] if junc_strands[i] else task_strand
                junc_map[(ch, st, int(gs[i]), int(ge[i]))] = int(junc_indices[i])

        try:
            sites = load_npz_values(task_dir / "splice_sites.values.npz")
        except Exception:
            sites = None

        donor_track = SITE_TRACK_MAPPING["donor+"] if task_strand == "+" else SITE_TRACK_MAPPING["donor-"]
        acceptor_track = SITE_TRACK_MAPPING["acceptor+"] if task_strand == "+" else SITE_TRACK_MAPPING["acceptor-"]

        for pr in pr_list:
            pr_chrom = str(pr.get(cm["chrom"], task_chrom))
            pr_strand = str(pr.get(cm["strand"], task_strand))
            i_start = int(pr[cm["pseudo_start"]])
            i_end = int(pr[cm["pseudo_end"]])
            donor = int(pr[cm["donor"]])
            acceptor = int(pr[cm["acceptor"]])

            jkey = (pr_chrom, pr_strand, i_start, i_end)
            ji = junc_map.get(jkey)

            result = {
                "pseudo_junction_id": pr[cm["pseudo_id"]],
                "matched_junction_id": pr.get(cm.get("matched_id", "matched_junction_id"), ""),
                "event_id": pr.get("event_id", ""),
                "gene_id": pr.get("gene_id", ""),
                "locus_id": lid,
                "event_type": pr.get("event_type", ""),
                "chrom": pr_chrom,
                "strand": pr_strand,
                "pseudo_intron_start_0based": i_start,
                "pseudo_intron_end_0based": i_end,
                "pseudo_intron_length": pr.get(cm.get("pseudo_len", "pseudo_intron_length"), ""),
                "observed_intron_length": pr.get("observed_intron_length", ""),
                "donor_boundary_0based": donor,
                "acceptor_boundary_0based": acceptor,
                "event_junction_source": pr.get("event_junction_source", ""),
                "event_junction_extraction_status": pr.get("event_junction_extraction_status", ""),
                "junction_annotation_class": pr.get("junction_annotation_class", ""),
                "_input_order": pr.get("_input_order", 0),
            }

            if ji is not None and jvals is not None:
                local["n_exact"] += 1
                if 0 <= ji < jvals.shape[0]:
                    result["alpha_junction_exact_match"] = True
                    result["alpha_junction_score_max"] = float(np.max(jvals[ji]))
                    result["alpha_junction_score_q95"] = float(np.percentile(jvals[ji], 95))
                    result["alpha_junction_score_mean"] = float(np.mean(jvals[ji]))
                    result["alpha_junction_score_max_zero_imputed"] = float(np.max(jvals[ji]))
                    result["alpha_junction_best_track_name"] = f"track_{int(np.argmax(jvals[ji]))}"
                else:
                    result["alpha_junction_exact_match"] = True
                    result["alpha_junction_score_max"] = np.nan
                    result["alpha_junction_score_q95"] = np.nan
                    result["alpha_junction_score_mean"] = np.nan
                    result["alpha_junction_score_max_zero_imputed"] = 0.0
                    result["alpha_junction_best_track_name"] = ""
            else:
                result["alpha_junction_exact_match"] = False
                result["alpha_junction_score_max"] = np.nan
                result["alpha_junction_score_q95"] = np.nan
                result["alpha_junction_score_mean"] = np.nan
                result["alpha_junction_score_max_zero_imputed"] = 0.0
                result["alpha_junction_best_track_name"] = ""

            if sites is not None:
                dp = donor - a_start
                ap = acceptor - a_start
                ds = get_site_score(sites, dp, donor_track, 1, a_width)
                asc = get_site_score(sites, ap, acceptor_track, 1, a_width)
                ds5 = get_site_score(sites, dp, donor_track, 5, a_width)
                as5 = get_site_score(sites, ap, acceptor_track, 5, a_width)

                for prefix, sc in [("donor", ds), ("acceptor", asc)]:
                    result[f"{prefix}_position_in_analysis_interval"] = dp if prefix == "donor" else ap
                    result[f"{prefix}_position_outside_analysis_interval"] = sc["position_outside_interval"]
                    result[f"{prefix}_pm1_boundary_clamped"] = sc["boundary_clamped"]
                    result[f"{prefix}_site_score_exact"] = sc["site_score_exact"]
                    result[f"{prefix}_site_score_max_pm1bp"] = sc[f"site_score_max_pm1bp"]
                result["donor_pm5_boundary_clamped"] = ds5["boundary_clamped"]
                result["acceptor_pm5_boundary_clamped"] = as5["boundary_clamped"]
                result["donor_site_score_max_pm5bp"] = ds5["site_score_max_pm5bp"]
                result["acceptor_site_score_max_pm5bp"] = as5["site_score_max_pm5bp"]

                d1, a1 = ds["site_score_max_pm1bp"], asc["site_score_max_pm1bp"]
                d5v, a5v = ds5["site_score_max_pm5bp"], as5["site_score_max_pm5bp"]
                result["site_score_min_pm1bp"] = float(np.nanmin([d1, a1])) if not (np.isnan(d1) or np.isnan(a1)) else np.nan
                result["site_score_mean_pm1bp"] = float(np.nanmean([d1, a1])) if not (np.isnan(d1) and np.isnan(a1)) else np.nan
                result["site_score_min_pm5bp"] = float(np.nanmin([d5v, a5v])) if not (np.isnan(d5v) or np.isnan(a5v)) else np.nan

                if ds["position_outside_interval"]: local["n_donor_outside"] += 1
                if asc["position_outside_interval"]: local["n_acceptor_outside"] += 1
            else:
                for pfx in ["donor", "acceptor"]:
                    result[f"{pfx}_position_in_analysis_interval"] = np.nan
                    result[f"{pfx}_position_outside_analysis_interval"] = True
                    result[f"{pfx}_pm1_boundary_clamped"] = False
                    result[f"{pfx}_pm5_boundary_clamped"] = False
                    result[f"{pfx}_site_score_exact"] = np.nan
                    result[f"{pfx}_site_score_max_pm1bp"] = np.nan
                    result[f"{pfx}_site_score_max_pm5bp"] = np.nan
                result["site_score_min_pm1bp"] = np.nan
                result["site_score_mean_pm1bp"] = np.nan
                result["site_score_min_pm5bp"] = np.nan

            results.append(result)

    return {"results": results, "counters": local, "errors": errors}


def _blank_pseudo(pr):
    r = {"pseudo_junction_id": pr.get("pseudo_junction_id", ""), "matched_junction_id": pr.get("matched_junction_id", ""),
         "event_id": pr.get("event_id", ""), "gene_id": pr.get("gene_id", ""), "locus_id": pr.get("locus_id", ""),
         "event_type": pr.get("event_type", ""), "chrom": pr.get("chrom", ""), "strand": pr.get("strand", ""),
         "pseudo_intron_start_0based": pr.get("pseudo_intron_start_0based", 0),
         "pseudo_intron_end_0based": pr.get("pseudo_intron_end_0based", 0),
         "pseudo_intron_length": pr.get("pseudo_intron_length", ""), "observed_intron_length": pr.get("observed_intron_length", ""),
         "donor_boundary_0based": pr.get("donor_boundary_0based", 0), "acceptor_boundary_0based": pr.get("acceptor_boundary_0based", 0),
         "event_junction_source": pr.get("event_junction_source", ""),
         "event_junction_extraction_status": pr.get("event_junction_extraction_status", ""),
         "junction_annotation_class": pr.get("junction_annotation_class", ""),
         "_input_order": pr.get("_input_order", 0),
         "alpha_junction_exact_match": False, "alpha_junction_score_max": np.nan, "alpha_junction_score_q95": np.nan,
         "alpha_junction_score_mean": np.nan, "alpha_junction_score_max_zero_imputed": 0.0, "alpha_junction_best_track_name": ""}
    for pfx in ["donor", "acceptor"]:
        r[f"{pfx}_position_in_analysis_interval"] = np.nan
        r[f"{pfx}_position_outside_analysis_interval"] = True
        r[f"{pfx}_pm1_boundary_clamped"] = False
        r[f"{pfx}_pm5_boundary_clamped"] = False
        r[f"{pfx}_site_score_exact"] = np.nan
        r[f"{pfx}_site_score_max_pm1bp"] = np.nan
        r[f"{pfx}_site_score_max_pm5bp"] = np.nan
    r["site_score_min_pm1bp"] = np.nan; r["site_score_mean_pm1bp"] = np.nan; r["site_score_min_pm5bp"] = np.nan
    return r


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 4: Score pseudo-junctions v2")
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--pseudo-junctions", required=True, type=Path)
    parser.add_argument("--alphagenome-index", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--n-workers", type=int, default=1)
    args = parser.parse_args(argv)

    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    index_dir = args.alphagenome_index

    # ── Compact index gate ──
    with open(index_dir / "alphagenome_junction_index_summary.json") as fh:
        idx = json.load(fh)
    checks = {
        "n_tasks_indexed==14901": idx.get("n_tasks_indexed") == 14901,
        "n_junctions_total>0": idx.get("n_junctions_total", 0) > 0,
        "n_coordinate_errors==0": idx.get("n_coordinate_errors", -1) == 0,
        "n_task_coordinate_conflicts==0": idx.get("n_task_coordinate_conflicts", -1) == 0,
        "n_tasks_using_metadata>0": idx.get("n_tasks_using_task_metadata_coordinates", 0) > 0,
        "write_full_junction_index==false": idx.get("write_full_junction_index", True) == False,
        "compact_task_index": idx.get("index_mode") == "compact_task_index",
    }
    if not all(checks.values()):
        log_time("Compact index validation FAILED. Aborting.")
        return 1
    log_time("AlphaGenome compact index validation passed before scoring.")

    # ── Load pseudo-junctions ──
    log_time("Loading pseudo-junctions...")
    pseudo = pd.read_csv(args.pseudo_junctions, sep="\t")
    pseudo["_input_order"] = range(len(pseudo))
    n_input = len(pseudo)
    log_time(f"Pseudo-junctions: {n_input} rows")

    # Detect column names
    avail = list(pseudo.columns)
    col_map = {
        "chrom": "chrom" if "chrom" in avail else "pseudo_chrom",
        "strand": "strand" if "strand" in avail else "pseudo_strand",
        "pseudo_start": "pseudo_intron_start_0based",
        "pseudo_end": "pseudo_intron_end_0based",
        "donor": "donor_boundary_0based",
        "acceptor": "acceptor_boundary_0based",
        "pseudo_id": "pseudo_junction_id",
        "matched_id": "matched_junction_id",
        "pseudo_len": "pseudo_intron_length",
    }
    log_time(f"Column mapping: {json.dumps(col_map)}")

    # ── Load task index ──
    task_index = pd.read_csv(index_dir / "alphagenome_task_index.tsv", sep="\t")
    junc_task_summary = pd.read_csv(index_dir / "alphagenome_junction_task_summary.tsv", sep="\t")
    no_junc_ids = set(junc_task_summary.loc[junc_task_summary["n_alpha_junctions"] == 0, "task_id"].astype(str))

    task_lookup: dict[str, dict] = {}
    locus_has_no_junc: dict[str, bool] = {}
    for _, tr in task_index.iterrows():
        lid = str(tr["locus_id"])
        if not lid or lid == "nan":
            continue
        try:
            astart = int(tr["analysis_start_0based"])
            awidth = int(tr["analysis_width_bp"])
        except (ValueError, TypeError):
            continue
        if lid not in task_lookup:
            task_lookup[lid] = {"task_dir": str(tr["task_dir"]), "analysis_start_0based": astart,
                                "analysis_width_bp": awidth, "strand": str(tr["strand"]), "chrom": str(tr["chrom"])}
            locus_has_no_junc[lid] = str(tr["task_id"]) in no_junc_ids

    # Group by locus
    pseudo_by_locus: dict[str, list] = {}
    for _, pr in pseudo.iterrows():
        lid = str(pr["locus_id"])
        pseudo_by_locus.setdefault(lid, []).append(pr.to_dict())
    items = list(pseudo_by_locus.items())
    log_time(f"Grouped into {len(items)} loci")

    # ── Multiprocessing ──
    n_workers = args.n_workers
    if n_workers > 1:
        chunks = [items[i::n_workers] for i in range(n_workers)]
        wargs = [{"chunk_items": c, "task_lookup": task_lookup, "locus_has_no_junc": locus_has_no_junc, "col_map": col_map} for c in chunks]
        log_time(f"Running {n_workers} workers, ~{len(chunks[0])} loci/worker")
        t0 = time.time()
        with mp.Pool(n_workers) as pool:
            worker_outputs = pool.map(_pseudo_worker, wargs)
        runtime = time.time() - t0
    else:
        log_time("Serial mode")
        t0 = time.time()
        worker_outputs = [_pseudo_worker({"chunk_items": items, "task_lookup": task_lookup, "locus_has_no_junc": locus_has_no_junc, "col_map": col_map})]
        runtime = time.time() - t0

    # ── Collect ──
    all_results = []
    all_errors = []
    csum = {"n_exact": 0, "n_donor_outside": 0, "n_acceptor_outside": 0,
            "n_task_matched": 0, "n_task_missing": 0, "n_task_no_junc": 0,
            "n_junc_index_used": 0, "n_row_pos_fallback": 0, "n_invalid_junc_index": 0, "n_jvals_mismatch": 0}
    for wo in worker_outputs:
        all_results.extend(wo["results"])
        all_errors.extend(wo.get("errors", []))
        for k in csum:
            csum[k] += wo["counters"].get(k, 0)

    if all_errors:
        pd.DataFrame(all_errors).to_csv(outdir / "script07_worker_errors.tsv", sep="\t", index=False)
        log_time(f"ERROR: {len(all_errors)} worker errors")
        return 1

    result_df = pd.DataFrame(all_results)
    result_df = result_df.sort_values("_input_order").drop(columns=["_input_order"])
    n_output = len(result_df)
    n_dup = int(result_df["pseudo_junction_id"].duplicated().sum()) if "pseudo_junction_id" in result_df.columns else 0
    n_missing = n_input - n_output
    output_ok = n_output == n_input and n_dup == 0

    result_df.to_csv(outdir / "pseudo_junction_alphagenome_scores.tsv", sep="\t", index=False)

    summary = {
        "n_input_pseudo_junctions": n_input, "n_output_rows": n_output,
        "output_rows_match_input": output_ok, "n_exact_junction_match": csum["n_exact"],
        "exact_match_rate": round(csum["n_exact"] / max(n_output, 1), 4),
        "exact_match_key": "chrom,strand,genomic_start_0based,genomic_end_0based",
        "n_donor_outside": csum["n_donor_outside"], "n_acceptor_outside": csum["n_acceptor_outside"],
        "n_workers": n_workers, "parallel_mode": n_workers > 1,
        "multiprocessing_start_method": mp.get_start_method(),
        "n_tasks_using_junction_index": csum["n_junc_index_used"],
        "n_tasks_using_row_position_fallback": csum["n_row_pos_fallback"],
        "n_tasks_with_invalid_junction_index": csum["n_invalid_junc_index"],
        "n_tasks_with_jvals_shape_mismatch": csum["n_jvals_mismatch"],
        "n_duplicate_pseudo_ids": n_dup, "n_missing": n_missing,
        "script_runtime_seconds": round(runtime, 1),
    }
    with open(outdir / "pseudo_junction_alphagenome_score_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)

    log_time(f"Pseudo score summary: {json.dumps(summary, indent=2)}")
    log_time("Script 07 complete" if output_ok else "Script 07 output validation FAIL")
    return 0 if output_ok else 1


if __name__ == "__main__":
    sys.exit(main())
