#!/usr/bin/env python3
"""Score observed DRS junctions with saved AlphaGenome outputs.

Purpose:
  For each DRS-observed splice junction, extract strand-aware exact-match
  SPLICE_JUNCTIONS support and donor/acceptor SPLICE_SITES support from saved
  AlphaGenome task results.

Required inputs:
  --drs-junctions from script 03 and --alphagenome-index from script 04.
  The compact index points to saved AlphaGenome task directories containing
  splice_junctions.* and splice_sites.* files.

Main outputs:
  drs_junction_alphagenome_scores.tsv, drs_junction_alphagenome_score_summary.json,
  and task_lookup_qc.json in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only reads saved local
  AlphaGenome SPLICE_JUNCTIONS and SPLICE_SITES outputs.

Exact-match key: (chrom, strand, genomic_start_0based, genomic_end_0based)
Supports multiprocessing via --n-workers.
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
EXPECTED_TRACK_COUNT = 90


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


# ── Worker function (top-level for picklability) ──

def _worker_process_chunk(args: dict) -> dict:
    """Process one chunk of (locus_id, drs_list) items."""
    chunk_items = args["chunk_items"]
    task_lookup = args["task_lookup"]
    locus_has_no_junc = args["locus_has_no_junc"]

    results = []
    local = {
        "n_exact": 0, "n_donor_outside": 0, "n_acceptor_outside": 0,
        "n_donor_clamped_1": 0, "n_acc_clamped_1": 0,
        "n_task_matched": 0, "n_task_missing": 0, "n_task_no_junc": 0,
        "n_junc_index_used": 0, "n_row_pos_fallback": 0, "n_invalid_junc_index": 0,
        "n_jvals_mismatch": 0,
    }
    errors = []

    for lid, drs_list in chunk_items:
        tk = task_lookup.get(lid)
        if tk is None:
            local["n_task_missing"] += 1
            for dr in drs_list:
                results.append(_blank_result(dr, "no_task"))
            continue

        local["n_task_matched"] += 1
        if locus_has_no_junc.get(lid, False):
            local["n_task_no_junc"] += 1

        task_dir = Path(tk["task_dir"])
        a_start = tk["analysis_start_0based"]
        a_width = tk["analysis_width_bp"]
        task_strand = tk["strand"]
        task_chrom = tk["chrom"]

        # Read junctions.tsv
        try:
            junc_df = pd.read_csv(task_dir / "splice_junctions.junctions.tsv", sep="\t")
            n_task_juncs = len(junc_df)
        except Exception:
            for dr in drs_list:
                results.append(_blank_result(dr, "junctions_tsv_read_error"))
            continue

        # Load junction values
        try:
            jvals = load_npz_values(task_dir / "splice_junctions.values.npz")
        except Exception:
            jvals = None

        if jvals is not None and jvals.shape[0] != n_task_juncs:
            local["n_jvals_mismatch"] += 1
            errors.append({"locus_id": lid, "error": f"jvals rows {jvals.shape[0]} != junctions.tsv rows {n_task_juncs}"})
            for dr in drs_list:
                results.append(_blank_result(dr, "jvals_shape_mismatch"))
            continue

        has_no_juncs = n_task_juncs == 0
        has_genomic = "genomic_start_0based" in junc_df.columns

        # Build strand-aware junc_map
        junc_map: dict[tuple, int] = {}
        if not has_no_juncs:
            if has_genomic:
                gs = junc_df["genomic_start_0based"].astype(int).values
                ge = junc_df["genomic_end_0based"].astype(int).values
            else:
                rs_val = junc_df["relative_start"].astype(int).values
                re_val = junc_df["relative_end"].astype(int).values
                gs = a_start + rs_val
                ge = a_start + re_val

            # Determine chrom and strand per junction
            if "chromosome" in junc_df.columns:
                junc_chroms = junc_df["chromosome"].fillna("").astype(str).values
            else:
                junc_chroms = np.array([task_chrom] * n_task_juncs)

            if "strand" in junc_df.columns:
                junc_strands = junc_df["strand"].fillna("").astype(str).values
            else:
                junc_strands = np.array([task_strand] * n_task_juncs)

            # Validate junction_index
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

            # Build map: (chrom, strand, gs, ge) → jvals_row_index
            for i in range(n_task_juncs):
                ch = junc_chroms[i] if junc_chroms[i] else task_chrom
                st = junc_strands[i] if junc_strands[i] else task_strand
                junc_map[(ch, st, int(gs[i]), int(ge[i]))] = int(junc_indices[i])

        # Load splice sites
        try:
            sites = load_npz_values(task_dir / "splice_sites.values.npz")
        except Exception:
            sites = None

        donor_track = SITE_TRACK_MAPPING["donor+"] if task_strand == "+" else SITE_TRACK_MAPPING["donor-"]
        acceptor_track = SITE_TRACK_MAPPING["acceptor+"] if task_strand == "+" else SITE_TRACK_MAPPING["acceptor-"]

        for dr in drs_list:
            dr_chrom = str(dr.get("chrom", task_chrom))
            dr_strand = str(dr.get("strand", task_strand))
            i_start = int(dr["intron_start_0based"])
            i_end = int(dr["intron_end_0based"])
            donor = int(dr["donor_boundary_0based"])
            acceptor = int(dr["acceptor_boundary_0based"])

            jkey = (dr_chrom, dr_strand, i_start, i_end)
            ji = junc_map.get(jkey)

            result = {
                "junction_id": dr["junction_id"],
                "event_id": dr["event_id"],
                "gene_id": dr["gene_id"],
                "locus_id": lid,
                "event_type": dr["event_type"],
                "chrom": dr_chrom,
                "strand": dr_strand,
                "intron_start_0based": i_start,
                "intron_end_0based": i_end,
                "intron_length": dr["intron_length"],
                "donor_boundary_0based": donor,
                "acceptor_boundary_0based": acceptor,
                "junction_annotation_class": dr.get("junction_annotation_class", ""),
                "is_gencode_annotated_junction": dr.get("is_gencode_annotated_junction", False),
                "event_junction_source": dr.get("event_junction_source", ""),
                "event_junction_extraction_status": dr.get("event_junction_extraction_status", ""),
                "event_total_TPM_max": dr.get("event_total_TPM_max", ""),
                "event_alt_TPM_max": dr.get("event_alt_TPM_max", ""),
                "PSI_range_expr_qualified": dr.get("PSI_range_expr_qualified", ""),
                "_input_order": dr.get("_input_order", 0),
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
                if ds["boundary_clamped"]: local["n_donor_clamped_1"] += 1
                if asc["boundary_clamped"]: local["n_acc_clamped_1"] += 1
            else:
                _fill_blank_site_scores(result)

            results.append(result)

    return {"results": results, "counters": local, "errors": errors}


def _blank_result(dr, reason):
    r = {
        "junction_id": dr["junction_id"], "event_id": dr["event_id"], "gene_id": dr.get("gene_id", ""),
        "locus_id": dr.get("locus_id", ""), "event_type": dr.get("event_type", ""),
        "chrom": dr.get("chrom", ""), "strand": dr.get("strand", ""),
        "intron_start_0based": dr.get("intron_start_0based", 0),
        "intron_end_0based": dr.get("intron_end_0based", 0),
        "intron_length": dr.get("intron_length", 0),
        "donor_boundary_0based": dr.get("donor_boundary_0based", 0),
        "acceptor_boundary_0based": dr.get("acceptor_boundary_0based", 0),
        "junction_annotation_class": dr.get("junction_annotation_class", ""),
        "is_gencode_annotated_junction": dr.get("is_gencode_annotated_junction", False),
        "event_junction_source": dr.get("event_junction_source", ""),
        "event_junction_extraction_status": dr.get("event_junction_extraction_status", ""),
        "event_total_TPM_max": dr.get("event_total_TPM_max", ""),
        "event_alt_TPM_max": dr.get("event_alt_TPM_max", ""),
        "PSI_range_expr_qualified": dr.get("PSI_range_expr_qualified", ""),
        "_input_order": dr.get("_input_order", 0),
        "alpha_junction_exact_match": False,
        "alpha_junction_score_max": np.nan, "alpha_junction_score_q95": np.nan,
        "alpha_junction_score_mean": np.nan, "alpha_junction_score_max_zero_imputed": 0.0,
        "alpha_junction_best_track_name": "",
    }
    _fill_blank_site_scores(r)
    return r


def _fill_blank_site_scores(r):
    for pfx in ["donor", "acceptor"]:
        r[f"{pfx}_position_in_analysis_interval"] = np.nan
        r[f"{pfx}_position_outside_analysis_interval"] = True
        r[f"{pfx}_pm1_boundary_clamped"] = False
        r[f"{pfx}_pm5_boundary_clamped"] = False
        r[f"{pfx}_site_score_exact"] = np.nan
        r[f"{pfx}_site_score_max_pm1bp"] = np.nan
        r[f"{pfx}_site_score_max_pm5bp"] = np.nan
    r["site_score_min_pm1bp"] = np.nan
    r["site_score_mean_pm1bp"] = np.nan
    r["site_score_min_pm5bp"] = np.nan


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 3: Score DRS junctions v4")
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--drs-junctions", required=True, type=Path)
    parser.add_argument("--alphagenome-index", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--n-workers", type=int, default=1)
    args = parser.parse_args(argv)

    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    index_dir = args.alphagenome_index

    # ── Compact index validation ──
    with open(index_dir / "alphagenome_junction_index_summary.json", "r") as fh:
        idx_summary = json.load(fh)
    gate_checks = {
        "n_tasks_indexed == 14901": idx_summary.get("n_tasks_indexed") == 14901,
        "n_junctions_total > 0": idx_summary.get("n_junctions_total", 0) > 0,
        "n_coordinate_errors == 0": idx_summary.get("n_coordinate_errors", -1) == 0,
        "n_task_coordinate_conflicts == 0": idx_summary.get("n_task_coordinate_conflicts", -1) == 0,
        "n_tasks_using_task_metadata_coordinates > 0": idx_summary.get("n_tasks_using_task_metadata_coordinates", 0) > 0,
        "write_full_junction_index == false": idx_summary.get("write_full_junction_index", True) == False,
        "index_mode == compact_task_index": idx_summary.get("index_mode") == "compact_task_index",
    }
    if not all(gate_checks.values()):
        log_time("AlphaGenome compact index validation failed; scoring aborted.")
        for c, r in gate_checks.items():
            if not r:
                log_time(f"  FAILED: {c}")
        return 1
    log_time("AlphaGenome compact index validation passed before scoring.")

    # ── Load inputs ──
    log_time("Loading inputs...")
    drs_junctions = pd.read_csv(args.drs_junctions, sep="\t")
    drs_junctions["_input_order"] = range(len(drs_junctions))
    n_input = len(drs_junctions)
    log_time(f"DRS junctions: {n_input} rows")

    for c in ["intron_start_0based", "intron_end_0based", "donor_boundary_0based", "acceptor_boundary_0based", "intron_length"]:
        if c in drs_junctions.columns:
            drs_junctions[c] = pd.to_numeric(drs_junctions[c], errors="coerce").astype("Int64")

    task_index = pd.read_csv(index_dir / "alphagenome_task_index.tsv", sep="\t")
    junc_task_summary = pd.read_csv(index_dir / "alphagenome_junction_task_summary.tsv", sep="\t")
    no_junc_task_ids = set(junc_task_summary.loc[junc_task_summary["n_alpha_junctions"] == 0, "task_id"].astype(str))

    # Build task lookup + no_junc map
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
            task_lookup[lid] = {
                "task_dir": str(tr["task_dir"]),
                "analysis_start_0based": astart,
                "analysis_width_bp": awidth,
                "strand": str(tr["strand"]),
                "chrom": str(tr["chrom"]),
            }
            locus_has_no_junc[lid] = str(tr["task_id"]) in no_junc_task_ids

    # Group DRS by locus
    drs_by_locus: dict[str, list] = {}
    for _, dr in drs_junctions.iterrows():
        lid = str(dr["locus_id"])
        drs_by_locus.setdefault(lid, []).append(dr.to_dict())

    items = list(drs_by_locus.items())
    n_target_loci = len(items)
    log_time(f"DRS junctions grouped into {n_target_loci} loci")

    # ── Multiprocessing ──
    n_workers = args.n_workers
    if n_workers > 1:
        chunks = [items[i::n_workers] for i in range(n_workers)]
        worker_args = [{"chunk_items": c, "task_lookup": task_lookup, "locus_has_no_junc": locus_has_no_junc} for c in chunks]
        log_time(f"Running with {n_workers} workers, {len(chunks[0])} loci/worker")
        t0 = time.time()
        with mp.Pool(n_workers) as pool:
            worker_outputs = pool.map(_worker_process_chunk, worker_args)
        runtime = time.time() - t0
    else:
        log_time(f"Running in serial mode")
        t0 = time.time()
        worker_outputs = [_worker_process_chunk({"chunk_items": items, "task_lookup": task_lookup, "locus_has_no_junc": locus_has_no_junc})]
        runtime = time.time() - t0

    # ── Collect results ──
    all_results = []
    all_errors = []
    counters_sum = {
        "n_exact": 0, "n_donor_outside": 0, "n_acceptor_outside": 0,
        "n_donor_clamped_1": 0, "n_acc_clamped_1": 0,
        "n_task_matched": 0, "n_task_missing": 0, "n_task_no_junc": 0,
        "n_junc_index_used": 0, "n_row_pos_fallback": 0, "n_invalid_junc_index": 0,
        "n_jvals_mismatch": 0,
    }
    for wo in worker_outputs:
        all_results.extend(wo["results"])
        all_errors.extend(wo.get("errors", []))
        for k in counters_sum:
            counters_sum[k] += wo["counters"].get(k, 0)

    # Error check
    if all_errors:
        pd.DataFrame(all_errors).to_csv(outdir / "script05_worker_errors.tsv", sep="\t", index=False)
        log_time(f"ERROR: {len(all_errors)} worker errors. See script05_worker_errors.tsv")
        return 1

    # Sort by input order
    result_df = pd.DataFrame(all_results)
    result_df = result_df.sort_values("_input_order").drop(columns=["_input_order"])
    n_output = len(result_df)

    # QC checks
    n_dup = int(result_df["junction_id"].duplicated().sum())
    n_missing = n_input - n_output
    output_ok = n_output == n_input and n_dup == 0 and n_missing == 0

    # Write output
    result_df.to_csv(outdir / "drs_junction_alphagenome_scores.tsv", sep="\t", index=False)

    # task_lookup_qc
    n_valid_locus = sum(1 for _, tr in task_index.iterrows() if str(tr.get("locus_id", "")) and str(tr["locus_id"]) != "nan")
    task_qc = {
        "n_tasks_in_task_index": int(len(task_index)),
        "n_tasks_with_valid_locus_id": n_valid_locus,
        "n_tasks_with_valid_analysis_coordinates": int(len(task_lookup)),
        "n_unique_loci_in_task_index": int(len(task_lookup)),
        "n_target_loci": n_target_loci,
        "n_target_loci_matched_to_task": counters_sum["n_task_matched"],
        "n_target_loci_missing_task": counters_sum["n_task_missing"],
        "n_tasks_with_no_junctions": int(len(no_junc_task_ids)),
        "n_target_loci_mapping_to_no_junction_tasks": counters_sum["n_task_no_junc"],
    }
    with open(outdir / "task_lookup_qc.json", "w") as fh:
        json.dump(task_qc, fh, indent=2, default=str)

    score_summary = {
        "n_total_junctions": n_output,
        "n_exact_junction_match": counters_sum["n_exact"],
        "n_no_junction_match": n_output - counters_sum["n_exact"],
        "exact_match_rate": round(counters_sum["n_exact"] / max(n_output, 1), 4),
        "exact_match_key": "chrom,strand,genomic_start_0based,genomic_end_0based",
        "n_donor_positions_outside_analysis_interval": counters_sum["n_donor_outside"],
        "n_acceptor_positions_outside_analysis_interval": counters_sum["n_acceptor_outside"],
        "n_donor_pm1_boundary_clamped": counters_sum["n_donor_clamped_1"],
        "n_acceptor_pm1_boundary_clamped": counters_sum["n_acc_clamped_1"],
        "n_workers": n_workers,
        "parallel_mode": n_workers > 1,
        "multiprocessing_start_method": mp.get_start_method(),
        "n_tasks_using_junction_index": counters_sum["n_junc_index_used"],
        "n_tasks_using_row_position_fallback": counters_sum["n_row_pos_fallback"],
        "n_tasks_with_invalid_junction_index": counters_sum["n_invalid_junc_index"],
        "n_tasks_with_jvals_shape_mismatch": counters_sum["n_jvals_mismatch"],
        "n_input_junctions": n_input,
        "n_output_rows": n_output,
        "output_rows_match_input": output_ok,
        "n_duplicate_junction_ids": n_dup,
        "n_missing_junction_ids_after_scoring": n_missing,
        "script_runtime_seconds": round(runtime, 1),
    }
    with open(outdir / "drs_junction_alphagenome_score_summary.json", "w") as fh:
        json.dump(score_summary, fh, indent=2, default=str)

    log_time(f"Score summary: {json.dumps(score_summary, indent=2)}")
    if output_ok:
        log_time("Script 05 complete: output validation PASS")
    else:
        log_time(f"Script 05 complete: output validation FAIL (dup={n_dup}, missing={n_missing})")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
