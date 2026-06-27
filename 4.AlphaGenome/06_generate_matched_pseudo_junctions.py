#!/usr/bin/env python3
"""Generate matched pseudo-junctions for observed DRS junctions.

Purpose:
  Create pseudo-junctions within the same gene body and strand as each
  observed DRS junction, matched by log10 intron length bins, for use as a
  sequence-based background.

Required inputs:
  --root containing candidate_gene_coordinates.tsv and sequence_manifest.tsv,
  --drs-junctions from script 03, and --gencode-junctions from script 00.

Main outputs:
  matched_pseudo_junctions.tsv, matched_pseudo_junction_summary.json, and
  gene_body_coordinate_audit.tsv in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only generates local
  pseudo-junction coordinate tables.

length_bin = floor(log10(intron_length) / 0.5) * 0.5
For bin b: pseudo_len ∈ [ceil(10^b), floor(10^(b+0.5))-1]
Adjacent fallback: b-0.5, b+0.5
"""

from __future__ import annotations

import argparse
import json
import math
import random
import sys
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


def log10_bin(length: int) -> float:
    if length <= 0:
        return 0.0
    return math.floor(math.log10(length) / 0.5) * 0.5


def bin_length_range(bin_val: float) -> tuple[int, int]:
    """Return (lo_len, hi_len) for a given log10 bin value."""
    lo = int(math.ceil(10 ** bin_val))
    hi = int(math.floor(10 ** (bin_val + 0.5))) - 1
    if lo < 1:
        lo = 1
    if hi < lo:
        hi = lo
    return lo, hi


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 4: Matched pseudo-junctions v2")
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--drs-junctions", required=True, type=Path)
    parser.add_argument("--gencode-junctions", required=True, type=Path)
    parser.add_argument("--n-pseudo-per-junction", type=int, default=5)
    parser.add_argument("--seed", type=int, default=202605)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args(argv)

    root = args.root
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    N_TARGET = args.n_pseudo_per_junction

    # ── Load inputs ──
    log_time("Loading gene coordinates...")
    gene_coords = pd.read_csv(root / "candidate_gene_coordinates.tsv", sep="\t", dtype=str)
    cols = list(gene_coords.columns)

    if "start_0based" in cols and "end_0based" in cols:
        gs_col, ge_col = "start_0based", "end_0based"
        coord_src = "start_0based/end_0based"
        coord_sys = "0based_half_open"
    elif "start_1based" in cols and "end_1based" in cols:
        gene_coords["_gs"] = pd.to_numeric(gene_coords["start_1based"], errors="coerce") - 1
        gene_coords["_ge"] = pd.to_numeric(gene_coords["end_1based"], errors="coerce")
        gs_col, ge_col = "_gs", "_ge"
        coord_src = "start_1based/end_1based (converted)"
        coord_sys = "converted_1based_to_0based"
    else:
        log_time(f"ERROR: Cannot determine gene body columns from {cols}")
        return 1

    gene_body: dict[str, dict] = {}
    for _, gr in gene_coords.iterrows():
        lid = str(gr["locus_id"])
        gene_body[lid] = {"gs": int(float(gr[gs_col])), "ge": int(float(gr[ge_col])),
                          "chrom": str(gr.get("seqnames", gr.get("chrom", ""))),
                          "strand": str(gr.get("strand", "+"))}

    log_time(f"Gene body: {len(gene_body)} loci, source={coord_src}, system={coord_sys}")

    manifest = pd.read_csv(root / "sequence_manifest.tsv", sep="\t", dtype=str)
    ai: dict[str, dict] = {}
    for _, mr in manifest.iterrows():
        lid = str(mr["locus_id"])
        if lid not in ai:
            ai[lid] = {"as": int(mr["analysis_start_0based"]), "ae": int(mr["analysis_end_0based"])}

    drs = pd.read_csv(args.drs_junctions, sep="\t")
    n_drs_total = len(drs)
    log_time(f"DRS junctions: {n_drs_total}")

    gencode = pd.read_csv(args.gencode_junctions, sep="\t")
    gencode_keys = set()
    for _, gr in gencode.iterrows():
        gencode_keys.add((str(gr["chrom"]), str(gr["strand"]),
                          int(gr["intron_start_0based"]), int(gr["intron_end_0based"])))

    # Build DRS key sets per locus
    drs_keys_per_locus: dict[str, set] = {}
    for _, dr in drs.iterrows():
        lid = str(dr["locus_id"])
        k = (str(dr["chrom"]), str(dr["strand"]), int(dr["intron_start_0based"]), int(dr["intron_end_0based"]))
        drs_keys_per_locus.setdefault(lid, set()).add(k)

    log_time("Generating matched pseudo-junctions...")

    pseudo_rows = []
    junc_pseudo_counts = {}  # observed_junction_id -> n_pseudo
    n_zero = 0
    n_partial = 0
    n_full = 0
    n_adjacent = 0
    n_obs_exact_bin = 0
    n_obs_adjacent_bin = 0
    pid_counter = 0
    n_outside = 0
    n_overlap_obs = 0
    n_invalid_coords = 0
    n_invalid_bin = 0
    n_bin_mismatch = 0

    for _, dr in drs.iterrows():
        lid = str(dr["locus_id"])
        obs_chrom = str(dr["chrom"])
        obs_strand = str(dr["strand"])
        obs_start = int(dr["intron_start_0based"])
        obs_end = int(dr["intron_end_0based"])
        obs_len = obs_end - obs_start
        obs_bin = log10_bin(obs_len)
        junc_id = dr["junction_id"]

        gb = gene_body.get(lid)
        if gb is None:
            n_zero += 1
            junc_pseudo_counts[junc_id] = 0
            continue

        ia = ai.get(lid, {"as": gb["gs"], "ae": gb["ge"]})
        samp_start = max(gb["gs"], ia["as"])
        samp_end = min(gb["ge"], ia["ae"])
        if samp_end <= samp_start:
            n_zero += 1
            junc_pseudo_counts[junc_id] = 0
            continue

        drs_keys = drs_keys_per_locus.get(lid, set())
        obs_key = (obs_chrom, obs_strand, obs_start, obs_end)

        generated = []
        bin_used = "exact_bin"

        # Exact bin first
        lo, hi = bin_length_range(obs_bin)
        if hi >= lo:
            for _ in range(N_TARGET * 20):  # up to 20 attempts per needed pseudo
                if len(generated) >= N_TARGET:
                    break
                plen = rng.randint(lo, hi)
                if plen < 1:
                    continue
                max_start = samp_end - plen
                if max_start <= samp_start:
                    continue
                ps = rng.randint(samp_start, max_start)
                pe = ps + plen
                pkey = (obs_chrom, obs_strand, ps, pe)
                if pkey in drs_keys or pkey == obs_key or pkey in gencode_keys:
                    continue
                donor = ps if obs_strand == "+" else pe
                acceptor = pe if obs_strand == "+" else ps
                if donor < samp_start or donor >= samp_end or acceptor <= samp_start or acceptor > samp_end:
                    continue  # donor/acceptor must be within gene body
                generated.append((ps, pe, plen))

        # Adjacent bins if needed
        if len(generated) < N_TARGET:
            for adj_bin in [obs_bin - 0.5, obs_bin + 0.5]:
                if len(generated) >= N_TARGET:
                    break
                lo2, hi2 = bin_length_range(adj_bin)
                if hi2 < lo2:
                    continue
                n_adjacent += 1
                bin_used = "adjacent_bin"
                for _ in range(N_TARGET * 20):
                    if len(generated) >= N_TARGET:
                        break
                    plen = rng.randint(lo2, hi2)
                    if plen < 1:
                        continue
                    max_start = samp_end - plen
                    if max_start <= samp_start:
                        continue
                    ps = rng.randint(samp_start, max_start)
                    pe = ps + plen
                    pkey = (obs_chrom, obs_strand, ps, pe)
                    if pkey in drs_keys or pkey == obs_key or pkey in gencode_keys:
                        continue
                    donor = ps if obs_strand == "+" else pe
                    acceptor = pe if obs_strand == "+" else ps
                    if donor < samp_start or donor >= samp_end or acceptor <= samp_start or acceptor > samp_end:
                        continue
                    generated.append((ps, pe, plen))

        # Count per observed junction
        n_gen = len(generated)
        junc_pseudo_counts[junc_id] = n_gen
        if n_gen == 0:
            n_zero += 1
        elif n_gen < N_TARGET:
            n_partial += 1
        else:
            n_full += 1

        if bin_used == "exact_bin":
            n_obs_exact_bin += 1
        else:
            n_obs_adjacent_bin += 1

        # Write pseudo-junctions
        for ps, pe, plen in generated:
            pid_counter += 1
            pbin = log10_bin(plen)
            bin_match = "exact" if pbin == obs_bin else ("adjacent" if abs(pbin - obs_bin) <= 0.5 else "mismatch")
            if bin_match == "mismatch":
                n_bin_mismatch += 1

            donor = ps if obs_strand == "+" else pe
            acceptor = pe if obs_strand == "+" else ps
            within_gb = gb["gs"] <= ps and pe <= gb["ge"]
            if not within_gb:
                n_outside += 1
            within_ai = ia["as"] <= ps and pe <= ia["ae"]
            valid_coords = ps < pe and ps >= samp_start and pe <= samp_end

            pseudo_rows.append({
                "pseudo_junction_id": f"PSEUDO_{pid_counter:09d}",
                "matched_junction_id": junc_id,
                "event_id": dr.get("event_id", ""),
                "gene_id": dr.get("gene_id", ""),
                "locus_id": lid,
                "event_type": dr.get("event_type", ""),
                "event_junction_source": dr.get("event_junction_source", ""),
                "event_junction_extraction_status": dr.get("event_junction_extraction_status", ""),
                "junction_annotation_class": dr.get("junction_annotation_class", ""),
                "chrom": obs_chrom,
                "strand": obs_strand,
                "observed_intron_start_0based": obs_start,
                "observed_intron_end_0based": obs_end,
                "observed_intron_length": obs_len,
                "pseudo_intron_start_0based": ps,
                "pseudo_intron_end_0based": pe,
                "pseudo_intron_length": plen,
                "observed_log10_length_bin": obs_bin,
                "pseudo_log10_length_bin": pbin,
                "donor_boundary_0based": donor,
                "acceptor_boundary_0based": acceptor,
                "sampling_start_0based": samp_start,
                "sampling_end_0based": samp_end,
                "pseudo_within_gene_body": within_gb,
                "pseudo_within_analysis_interval": within_ai,
                "pseudo_valid_coordinates": valid_coords,
                "length_bin_match_status": bin_match,
                "pseudo_generation_status": bin_used,
                "pseudo_match_status": "exact" if bin_match == "exact" else "adjacent",
                "pseudo_sampling_status": "gene_body",
            })

        if len(pseudo_rows) % 200000 == 0:
            log_time(f"  Generated {len(pseudo_rows)} pseudo-junctions...")

    pseudo_df = pd.DataFrame(pseudo_rows)

    # ── QC ──
    n_pseudo_total = len(pseudo_df)
    n_outside_final = int((~pseudo_df["pseudo_within_gene_body"]).sum())
    n_invalid_coords_final = int((~pseudo_df["pseudo_valid_coordinates"]).sum())
    n_invalid_bin_final = int((pseudo_df["length_bin_match_status"] == "mismatch").sum())
    n_overlap_obs_final = 0  # our algorithm prevents overlap by construction
    n_dup_ids = int(pseudo_df["pseudo_junction_id"].duplicated().sum()) if not pseudo_df.empty else 0

    # Duplicate coordinates check
    if not pseudo_df.empty:
        coord_strs = pseudo_df["chrom"].astype(str) + ":" + pseudo_df["strand"].astype(str) + ":" + pseudo_df["pseudo_intron_start_0based"].astype(str) + "-" + pseudo_df["pseudo_intron_end_0based"].astype(str)
        n_dup_global = int(coord_strs.duplicated().sum())
        per_obs_dup = pseudo_df.groupby("matched_junction_id").apply(
            lambda g: g.duplicated(subset=["pseudo_intron_start_0based", "pseudo_intron_end_0based"]).sum()
        ).sum()
        n_dup_per_obs = int(per_obs_dup)
    else:
        n_dup_global = 0
        n_dup_per_obs = 0

    n_with_pseudo = int(pseudo_df["matched_junction_id"].nunique()) if not pseudo_df.empty else 0
    pseudo_per_obs = list(junc_pseudo_counts.values())
    if pseudo_per_obs:
        dist = {"min": int(np.min(pseudo_per_obs)), "median": float(np.median(pseudo_per_obs)),
                "mean": float(np.mean(pseudo_per_obs)), "max": int(np.max(pseudo_per_obs))}
    else:
        dist = {"min": 0, "median": 0, "mean": 0, "max": 0}

    # Write outputs
    pseudo_df.to_csv(outdir / "matched_pseudo_junctions.tsv", sep="\t", index=False)

    # Per-pseudo-row-level counts (computed from final pseudo_df)
    n_pseudo_exact = int((pseudo_df["length_bin_match_status"] == "exact").sum()) if not pseudo_df.empty else 0
    n_pseudo_adjacent = int((pseudo_df["length_bin_match_status"] == "adjacent").sum()) if not pseudo_df.empty else 0

    # Recompute overlap with observed from final output
    obs_keys_all = set()
    for _, dr in drs.iterrows():
        obs_keys_all.add((str(dr["chrom"]), str(dr["strand"]),
                          int(dr["intron_start_0based"]), int(dr["intron_end_0based"])))
    n_overlap_recomputed = 0
    if not pseudo_df.empty:
        for _, pr in pseudo_df.iterrows():
            k = (str(pr["chrom"]), str(pr["strand"]),
                 int(pr["pseudo_intron_start_0based"]), int(pr["pseudo_intron_end_0based"]))
            if k in obs_keys_all:
                n_overlap_recomputed += 1

    summary = {
        "n_observed_junctions_input": n_drs_total,
        "n_observed_junctions_with_pseudo": n_with_pseudo,
        "n_observed_junctions_with_zero_pseudo": n_zero,
        "n_observed_junctions_with_partial_pseudo": n_partial,
        "n_observed_junctions_with_full_5_pseudo": n_full,
        "n_pseudo_junctions_total": n_pseudo_total,
        "pseudo_per_observed_distribution": dist,
        "n_pseudo_outside_gene_body": n_outside_final,
        "n_pseudo_overlap_observed_junctions": n_overlap_recomputed,
        "n_pseudo_with_invalid_coordinates": n_invalid_coords_final,
        "n_pseudo_with_invalid_length_bin": n_invalid_bin_final,
        "n_pseudo_bin_mismatch_unexpected": n_bin_mismatch,
        "n_pseudo_duplicate_ids": n_dup_ids,
        "n_pseudo_duplicate_coordinates_within_observed": n_dup_per_obs,
        "n_pseudo_duplicate_coordinates_global": n_dup_global,
        "n_observed_junctions_using_exact_length_bin": n_obs_exact_bin,
        "n_observed_junctions_using_adjacent_length_bin": n_obs_adjacent_bin,
        "n_pseudo_generated_from_exact_length_bin": n_pseudo_exact,
        "n_pseudo_generated_from_adjacent_length_bin": n_pseudo_adjacent,
        "gene_body_coordinate_source": coord_src,
        "gene_body_coordinate_system": coord_sys,
        "length_bin_definition": "length_bin = floor(log10(intron_length) / 0.5) * 0.5",
        "pseudo_length_sampling_range_definition": "for bin b, sample from [ceil(10^b), floor(10^(b+0.5))-1]",
        "pseudo_sampling_space": "gene_body",
        "random_seed": args.seed,
        "n_pseudo_per_junction_target": N_TARGET,
    }
    with open(outdir / "matched_pseudo_junction_summary.json", "w") as fh:
        json.dump(summary, fh, indent=2, default=str)

    log_time(f"Summary: {json.dumps(summary, indent=2)}")
    log_time("Script 06 complete")
    return 0 if n_outside_final == 0 and n_invalid_coords_final == 0 and n_bin_mismatch == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
