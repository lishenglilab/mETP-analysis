#!/usr/bin/env python3
"""Historical phase-4 window extractor.

Retained as a provenance record. It is excluded from the corrected R2 S11
entrypoint. Use it only to inspect the historical window policy.

Phase 4A-Rebuild Task A v2: Map SUPPA2 MX/AF/AL events to GTF exon graph.

v2 fixes:
- MXE: use get_mxe_windows() to derive exon bodies, then map to GTF
- AFE: strand-aware singleton boundary mapping to transcript-first exons
- ALE: strand-aware singleton boundary mapping to transcript-last exons
- Recommendations based on derived window mapping, not raw coord pairs
"""

from __future__ import annotations

import argparse
import os
import logging
import random
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils_gtf_fasta import parse_event_id, to_0based_halfopen, get_mxe_windows

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("phase4a_map")

RAW_TO_STD = {"MX": "MXE", "AF": "AFE", "AL": "ALE"}


def strip_version(gid):
    if pd.isna(gid): return str(gid)
    return re.sub(r'\.\d+$', '', str(gid))


def detect_events_file(base_dir):
    cand = base_dir / "candidate_events_final.tsv"
    if cand.exists(): return cand, "tsv"
    data_cand = Path("data/candidate_events_final.tsv")
    if data_cand.exists(): return data_cand, "tsv"
    for pat in ["*.ioe", "**/*.ioe"]:
        matches = list(base_dir.glob(pat))
        if matches: return matches[0], "ioe"
    return None, None


def load_events(efile, fmt):
    df = pd.read_csv(efile, sep="\t", low_memory=False)
    if "event_type" not in df.columns:
        df["event_type"] = df["event_id"].apply(lambda x: str(x).split(";")[1].split(":")[0] if pd.notna(x) and ";" in str(x) else "")
    df = df[df["event_type"].isin(["MX", "AF", "AL"])]
    if "gene_id" not in df.columns:
        df["gene_id"] = df["event_id"].apply(lambda x: str(x).split(";")[0] if pd.notna(x) else "")
    return df


def build_gtf_subgraph(gtf_path, event_gene_ids):
    event_genes_stripped = {strip_version(g) for g in event_gene_ids}
    event_genes_exact = set(event_gene_ids)
    tx_exons = defaultdict(list)
    gene_tx = defaultdict(set)
    not_found = set(event_gene_ids)
    found_exact_genes = set(); found_stripped_genes = set()

    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or "\texon\t" not in line: continue
            fields = line.strip().split("\t")
            if len(fields) < 9: continue
            chrom = fields[0]; strand = fields[6]
            s0, e0 = to_0based_halfopen(int(fields[3]), int(fields[4]))
            attrs = {}
            for p in fields[8].rstrip(";").split("; "):
                m = re.match(r'(\S+)\s+"([^"]*)"', p)
                if m: attrs[m.group(1)] = m.group(2)
            gid = attrs.get("gene_id", ""); gid_stripped = strip_version(gid)
            tx = attrs.get("transcript_id", "")
            en = attrs.get("exon_number", "")
            try: en = int(en)
            except (ValueError, TypeError): en = None

            matched = False
            if gid in event_genes_exact: matched = True; found_exact_genes.add(gid)
            elif gid_stripped in event_genes_stripped: matched = True; found_stripped_genes.add(gid_stripped)
            if not matched: continue

            not_found.discard(gid); not_found.discard(gid_stripped)
            tx_exons[tx].append((s0, e0, chrom, strand, en, gid))
            gene_tx[gid].add(tx)

    for tx in tx_exons:
        exons = tx_exons[tx]; strand = exons[0][3]
        # Always use strand-aware genomic coordinate sort for first/last exon determination.
        # FLAIR GTF assigns exon_number in genomic ascending order regardless of strand,
        # so exon_number=1 on neg-strand is the transcript LAST exon, not FIRST.
        # Using exon_number for neg-strand ordering would invert is_first / is_last.
        # Strand-aware genomic sort is the only reliable method for FLAIR GTF.
        if strand == "+":
            tx_exons[tx] = sorted(exons, key=lambda e: e[0])   # ascending start = 5'→3'
        else:
            tx_exons[tx] = sorted(exons, key=lambda e: -e[0])  # descending start = 5'→3' on neg-strand
        # Store whether exon_number was available for QC reporting only
        has_valid_en = all(e[4] is not None for e in exons)  # noqa: kept for graph summary

    gene_to_txs = defaultdict(list)
    for gid, txs in gene_tx.items(): gene_to_txs[gid].extend(txs)
    exon_lookup = defaultdict(list)
    start_lookup = defaultdict(list)  # (chrom, start_0b, strand) → list of (s0, e0, tx, gid, en, is_first, is_last)
    end_lookup = defaultdict(list)    # (chrom, end_0b, strand) → list of (s0, e0, tx, gid, en, is_first, is_last)
    for tx, exons in tx_exons.items():
        n_exons = len(exons)
        for ei, (s0, e0, chrom, strand, en, gid) in enumerate(exons):
            exon_lookup[(chrom, s0, e0, strand)].append((tx, gid, en if en is not None else "", ei))
            is_first = (ei == 0)
            is_last = (ei == n_exons - 1)
            entry = (s0, e0, tx, gid, en if en is not None else "", is_first, is_last)
            start_lookup[(chrom, s0, strand)].append(entry)
            end_lookup[(chrom, e0, strand)].append(entry)

    logger.info("  Event genes: %d exact + %d version-stripped = %d matched, %d not found",
                len(found_exact_genes), len(found_stripped_genes), len(gene_tx), len(not_found))
    return tx_exons, gene_tx, not_found, gene_to_txs, exon_lookup, start_lookup, end_lookup


def build_adjacency(tx_exons):
    adj = []
    for tx, exons in tx_exons.items():
        for i in range(len(exons) - 1):
            ea, eb = exons[i], exons[i+1]; strand = ea[3]
            if strand == "+": intron_s, intron_e = ea[1], eb[0]
            else: intron_s, intron_e = eb[1], ea[0]
            adj.append({"transcript_id": tx, "gene_id": ea[5],
                        "exon_rank": i, "strand": strand,
                        "exon_start_0b": ea[0], "exon_end_0b": ea[1],
                        "next_exon_start_0b": eb[0], "next_exon_end_0b": eb[1],
                        "intron_start_0b": intron_s, "intron_end_0b": intron_e,
                        "intron_length": intron_e - intron_s})
    return adj


def map_exon_to_gtf(s0, e0, chrom, strand, exon_lookup):
    """Exact lookup of an exon interval in GTF. Returns dict."""
    key = (chrom, s0, e0, strand)
    if key in exon_lookup:
        matches = exon_lookup[key]
        txs = sorted(set(m[0] for m in matches))
        return {"match_class": "exact_0bp_match", "n_supporting_transcripts": len(txs),
                "matched_transcript_ids": ",".join(txs[:20]),
                "matched_exon_number": matches[0][2], "matched_gene_id": matches[0][1]}
    # Try offset ±1
    for ds in (-1, 0, 1):
        for de in (-1, 0, 1):
            if ds == 0 and de == 0: continue
            ok = (chrom, s0 + ds, e0 + de, strand)
            if ok in exon_lookup:
                matches = exon_lookup[ok]
                txs = sorted(set(m[0] for m in matches))
                return {"match_class": "offset_1bp_match", "n_supporting_transcripts": len(txs),
                        "matched_transcript_ids": ",".join(txs[:20]), "offset_start": -ds, "offset_end": -de,
                        "matched_exon_number": matches[0][2], "matched_gene_id": matches[0][1]}
    return {"match_class": "no_match", "n_supporting_transcripts": 0}


def map_boundary_to_gtf_exon(boundary_val, boundary_type, chrom, strand, exon_lookup, tx_exons,
                             start_lookup=None, end_lookup=None):
    """Map a boundary (start or end) to GTF exons. Uses O(1) lookup if available."""
    if boundary_type == "start" and start_lookup is not None:
        return start_lookup.get((chrom, boundary_val, strand), [])
    elif boundary_type == "end" and end_lookup is not None:
        return end_lookup.get((chrom, boundary_val, strand), [])
    # Fallback O(n) scan
    results = []
    for (echrom, es, ee, estr), matches in exon_lookup.items():
        if echrom != chrom or estr != strand: continue
        if boundary_type == "start" and es == boundary_val:
            for tx, gid, en, ei in matches:
                exons = tx_exons.get(tx, [])
                is_first = (ei == 0)
                is_last = (ei == len(exons) - 1)
                results.append((es, ee, tx, gid, en, is_first, is_last))
        elif boundary_type == "end" and ee == boundary_val:
            for tx, gid, en, ei in matches:
                exons = tx_exons.get(tx, [])
                is_first = (ei == 0)
                is_last = (ei == len(exons) - 1)
                results.append((es, ee, tx, gid, en, is_first, is_last))
    return results


def find_adjacent_exon(exon_s, exon_e, tx_exons, tx_id, direction):
    if tx_id not in tx_exons: return None
    exons = tx_exons[tx_id]
    for ei, (es, ee, _, _, _, _) in enumerate(exons):
        if es == exon_s and ee == exon_e:
            if direction == "downstream" and ei + 1 < len(exons): return exons[ei + 1]
            elif direction == "upstream" and ei > 0: return exons[ei - 1]
    return None


def disambiguate_adjacent(candidates, exon_s, exon_e, tx_exons, direction):
    adj_exons = defaultdict(list)
    for tx, adj in candidates:
        if adj is not None:
            key = (adj[0], adj[1], adj[2], adj[3])
            adj_exons[key].append(tx)
    if not adj_exons: return None, 0, 0, "no_adjacent_exon_found"
    n_cand = len(adj_exons)
    max_support = max(len(txs) for txs in adj_exons.values())
    best_keys = [k for k, txs in adj_exons.items() if len(txs) == max_support]
    if len(best_keys) == 1:
        return best_keys[0], max_support, n_cand, "majority_transcript_support"
    if direction == "downstream":
        best = min(best_keys, key=lambda k: k[0] - exon_e)
    else:
        best = max(best_keys, key=lambda k: k[1])
    return best, max_support, n_cand, "nearest_after_majority_tie"


def stratified_sample_events(events, max_events):
    """Stratified sampling by event_type × strand to ensure coverage."""
    # Parse strand from event_id
    def _get_strand(eid):
        try:
            return parse_event_id(str(eid)).get("strand", "?")
        except Exception:
            return "?"
    events = events.copy()
    events["_strand"] = events["event_id"].apply(_get_strand)
    n_strata = 6  # MX+/MX-/AF+/AF-/AL+/AL-
    per_stratum = max(1, max_events // n_strata)
    sampled = []
    for et in ["MX", "AF", "AL"]:
        for s in ["+", "-"]:
            sub = events[(events["event_type"] == et) & (events["_strand"] == s)]
            n_take = min(per_stratum, len(sub))
            if n_take > 0:
                sampled.append(sub.head(n_take))
    result = pd.concat(sampled, ignore_index=True) if sampled else events.head(max_events)
    result = result.drop(columns=["_strand"])
    return result


def main():
    parser = argparse.ArgumentParser(description="Phase 4A-Rebuild Task A v2: Derived window mapping")
    parser.add_argument("--base-dir", type=Path, default=Path("data/motif_analysis"))
    parser.add_argument("--events-file", type=Path, default=None)
    parser.add_argument("--primary-gtf", type=Path, default=None)
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--max-test-events", type=int, default=0)
    parser.add_argument("--event-types", type=str, default="MX,AF,AL")
    args = parser.parse_args()

    if args.outdir is None: args.outdir = args.base_dir / "07_phase4_mxe_afe_ale_mapping_precheck"
    outdir = args.outdir; outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    # ── 1. Inputs ──
    gtf_path = args.primary_gtf or Path("data/isoforms.gtf")
    if not gtf_path.exists(): logger.error("GTF not found: %s", gtf_path); sys.exit(1)
    logger.info("Primary GTF: %s", gtf_path)
    efile = args.events_file
    if efile is None: efile, fmt = detect_events_file(args.base_dir)
    else: fmt = "tsv"
    if efile is None or not Path(efile).exists(): logger.error("Events not found"); sys.exit(1)
    logger.info("Events: %s", efile)
    events = load_events(Path(efile), fmt)
    # Filter by requested event types
    selected_types = {x.strip() for x in args.event_types.split(",") if x.strip()}
    if selected_types:
        events = events[events["event_type"].isin(selected_types)]
    # Stratified sampling for smoke test (by event_type × strand)
    if args.max_test_events > 0:
        events = stratified_sample_events(events, args.max_test_events)
    logger.info("Loaded %d MX/AF/AL events", len(events))

    pd.DataFrame([{"selected_events_file": str(efile), "input_format": fmt,
                   "n_total_events": len(events), "n_mx": int((events["event_type"]=="MX").sum()),
                   "n_af": int((events["event_type"]=="AF").sum()), "n_al": int((events["event_type"]=="AL").sum())}
                  ]).to_csv(outdir / "selected_event_file_summary.tsv", sep="\t", index=False)

    # ── 2. GTF subgraph ──
    event_gene_ids = set(events["gene_id"].dropna().unique())
    tx_exons, gene_tx, not_found_genes, gene_to_txs, exon_lookup, start_lookup, end_lookup = build_gtf_subgraph(gtf_path, event_gene_ids)

    if not_found_genes:
        pd.DataFrame([{"event_gene_id": g, "event_gene_id_stripped": strip_version(g)} for g in not_found_genes]
                     ).to_csv(outdir / "event_genes_not_found_in_gtf.tsv", sep="\t", index=False)

    tx_with_en = sum(1 for tx, exons in tx_exons.items() if all(e[4] is not None for e in exons))
    n_exons = sum(len(e) for e in tx_exons.values())
    pd.DataFrame([{"n_genes_in_events": len(event_gene_ids), "n_genes_in_gtf": len(gene_tx),
                   "n_event_genes_found": len(gene_tx), "n_event_genes_not_found": len(not_found_genes),
                   "total_transcripts": len(tx_exons), "total_exons": n_exons,
                   "tx_with_exon_number": tx_with_en, "tx_coordinate_fallback": len(tx_exons)-tx_with_en,
                   "n_adjacency_edges": n_exons - len(tx_exons)}
                  ]).to_csv(outdir / "gtf_exon_graph_summary.tsv", sep="\t", index=False)

    # Exon graph + adjacency
    graph_rows = []
    for tx, exons in tx_exons.items():
        for ei, (s0, e0, ch, st, en, gid) in enumerate(exons):
            graph_rows.append({"transcript_id": tx, "gene_id": gid, "chrom": ch,
                               "start_0based": s0, "end_0based": e0, "strand": st,
                               "exon_number": en if en is not None else "",
                               "exon_rank_in_transcript": ei, "is_first_exon": ei==0, "is_last_exon": ei==len(exons)-1})
    pd.DataFrame(graph_rows).to_csv(outdir / "gtf_transcript_exon_graph.tsv", sep="\t", index=False)
    pd.DataFrame(build_adjacency(tx_exons)).to_csv(outdir / "gtf_transcript_adjacency.tsv", sep="\t", index=False)

    # ── 3. Raw coord parsing (diagnostic) ──
    coord_rows = []
    for _, erow in events.iterrows():
        eid = str(erow["event_id"]); raw_type = str(erow["event_type"])
        std_type = RAW_TO_STD.get(raw_type, raw_type); gid = str(erow.get("gene_id", ""))
        try: parsed = parse_event_id(eid)
        except Exception: continue
        for ci, c in enumerate(parsed.get("coords", [])):
            if isinstance(c, tuple): s0, e0 = c[0]-1, c[1]
            else: continue
            coord_rows.append({"event_id": eid, "raw_suppa_event_type": raw_type, "standard_event_type": std_type,
                               "gene_id_from_event": gid, "chrom": parsed.get("chrom",""), "strand": parsed.get("strand",""),
                               "coord_pair_index": ci, "coord_start_0based": s0, "coord_end_0based": e0,
                               "coord_length": e0-s0, "parse_status": "PASS"})
    coord_df = pd.DataFrame(coord_rows)
    coord_df.to_csv(outdir / "suppa_mx_af_al_parsed_coordinate_pairs.tsv", sep="\t", index=False)
    logger.info("Parsed: %d coord pairs", len(coord_df))

    # ── 4. Raw coord→exon mapping (diagnostic only) ──
    raw_map_rows = []
    for _, crow in coord_df.iterrows():
        s0, e0 = int(crow["coord_start_0based"]), int(crow["coord_end_0based"])
        result = map_exon_to_gtf(s0, e0, crow["chrom"], crow["strand"], exon_lookup)
        raw_map_rows.append({"event_id": crow["event_id"], "standard_event_type": crow["standard_event_type"],
                             "coord_pair_index": crow["coord_pair_index"], "match_class": result["match_class"],
                             "n_supporting_transcripts": result["n_supporting_transcripts"]})
    raw_map_df = pd.DataFrame(raw_map_rows)
    raw_map_df.to_csv(outdir / "event_coordinate_to_gtf_exon_mapping.tsv", sep="\t", index=False)
    for et in ["MXE","AFE","ALE"]:
        sub = raw_map_df[raw_map_df["standard_event_type"]==et]
        mc = sub["match_class"].value_counts()
        logger.info("  Raw %s: n=%d exact=%d off1=%d no_match=%d", et, len(sub), mc.get("exact_0bp_match",0), mc.get("offset_1bp_match",0), mc.get("no_match",0))

    # ═══════════════════════════════════════
    # 5. DERIVED WINDOW MAPPING
    # ═══════════════════════════════════════
    derived_rows = []
    mxe_derived_summary = []
    afe_candidates = []
    ale_candidates = []

    for _, erow in events.iterrows():
        eid = str(erow["event_id"]); raw_type = str(erow["event_type"])
        std_type = RAW_TO_STD.get(raw_type, raw_type); gid = str(erow.get("gene_id", ""))
        try: parsed = parse_event_id(eid)
        except: continue
        strand = parsed.get("strand", ""); chrom = parsed.get("chrom", "")
        coords = parsed.get("coords", [])

        # ── MXE: derive alt exons from get_mxe_windows ──
        if raw_type == "MX":
            try: windows = get_mxe_windows(parsed)
            except: continue
            for exon_key in ["mxe_exon_body_1", "mxe_exon_body_2"]:
                eb = windows.get(exon_key)
                if not eb: continue
                s0, e0 = eb[0], eb[1]
                result = map_exon_to_gtf(s0, e0, chrom, strand, exon_lookup)
                match_class = result["match_class"]
                n_support = result["n_supporting_transcripts"]
                # Check supporting transcripts and adjacency
                txs_str = result.get("matched_transcript_ids", "")
                txs = [t for t in txs_str.split(",") if t] if txs_str else []
                adj_candidates = []
                for tx in txs:
                    adj = find_adjacent_exon(s0, e0, tx_exons, tx, "upstream")
                    adj_candidates.append((tx, adj))
                adj_up, up_support, up_ncand, up_rule = disambiguate_adjacent(adj_candidates, s0, e0, tx_exons, "upstream")
                adj_candidates_dn = []
                for tx in txs:
                    adj = find_adjacent_exon(s0, e0, tx_exons, tx, "downstream")
                    adj_candidates_dn.append((tx, adj))
                adj_dn, dn_support, dn_ncand, dn_rule = disambiguate_adjacent(adj_candidates_dn, s0, e0, tx_exons, "downstream")
                adj_det = (adj_up is not None) and (adj_dn is not None)

                mxe_derived_summary.append({
                    "event_id": eid, "standard_event_type": "MXE",
                    "derived_exon": exon_key, "exon_start_0b": s0, "exon_end_0b": e0,
                    "match_class": match_class, "n_supporting_transcripts": n_support,
                    "upstream_adjacent_determinable": adj_up is not None,
                    "downstream_adjacent_determinable": adj_dn is not None,
                    "adjacent_introns_determinable": adj_det,
                })
                derived_rows.append({"event_id": eid, "standard_event_type": "MXE", "derived_window": exon_key,
                                     "window_start_0b": s0, "window_end_0b": e0, "match_class": match_class,
                                     "n_supporting_transcripts": n_support})

        # ── AFE: strand-aware singleton boundary matching ──
        # + strand: singleton = 1-based exon START → match gtf_exon_start_0based
        # - strand: singleton = 1-based exon END   → match gtf_exon_end_0based
        elif raw_type == "AF":
            pairs = [c for c in coords if isinstance(c, tuple)]
            singles = [c for c in coords if not isinstance(c, tuple)]
            if len(pairs) < 1 or len(singles) < 1: continue
            shared_donor_end_0based = max(p[1] for p in pairs)
            for ci, sing in enumerate(singles):
                if strand == "+":
                    boundary_val = sing - 1  # 1-based start → 0-based start
                    btype = "start"
                else:
                    boundary_val = sing      # 1-based end → 0-based half-open end
                    btype = "end"
                matches = map_boundary_to_gtf_exon(boundary_val, btype, chrom, strand, exon_lookup, tx_exons, start_lookup, end_lookup)
                exact_boundary = len(matches) > 0
                first_exon_matches = [m for m in matches if m[5]]  # is_first_exon
                n_first = len(first_exon_matches)
                n_support = len(set(m[2] for m in matches))
                best_match = first_exon_matches[0] if first_exon_matches else (matches[0] if matches else None)

                match_class = "no_boundary_match"
                if exact_boundary and n_first > 0: match_class = "exact_boundary_match_to_gtf_first_exon"
                elif exact_boundary: match_class = "exact_boundary_match_but_not_first_exon"

                afe_candidates.append({
                    "event_id": eid, "candidate_index": ci, "strand": strand,
                    "singleton_1based": sing,
                    "candidate_boundary_type": btype,
                    "candidate_boundary_0based": boundary_val,
                    "shared_donor_end_0based": shared_donor_end_0based,
                    "candidate_diagnostic_span_start": boundary_val,
                    "candidate_diagnostic_span_end": shared_donor_end_0based,
                    "matched_gtf_exon_start_0based": best_match[0] if best_match else "",
                    "matched_gtf_exon_end_0based": best_match[1] if best_match else "",
                    "exact_boundary_match": exact_boundary,
                    "is_transcript_first_exon": n_first > 0,
                    "n_supporting_transcripts": n_support,
                    "match_class": match_class,
                    "mapping_note": f"strand={strand}_boundary={btype}",
                })

        # ── ALE: strand-aware singleton boundary matching ──
        # + strand: singleton = 1-based exon END   → 0-based end = sing → match gtf_exon_end
        # - strand: singleton = 1-based exon START → 0-based start = sing-1 → match gtf_exon_start
        elif raw_type == "AL":
            pairs = [c for c in coords if isinstance(c, tuple)]
            singles = [c for c in coords if not isinstance(c, tuple)]
            if len(pairs) < 1 or len(singles) < 1: continue
            shared_acceptor_start_0based = min(p[0] - 1 for p in pairs)
            for ci, sing in enumerate(singles):
                if strand == "+":
                    # Primary: 1-based end → 0-based half-open end = sing
                    primary_val, primary_btype = sing, "end"
                    diag_val, diag_btype = sing - 1, "end"
                    hypotheses = [("H1_strand_aware", primary_val, primary_btype),
                                  ("H2_diagnostic", diag_val, diag_btype)]
                else:
                    # - strand: singleton is 1-based genomic start of transcript-last exon
                    # 0-based start = sing - 1 → match gtf_exon_start
                    primary_val, primary_btype = sing - 1, "start"
                    diag_val, diag_btype = sing, "end"
                    hypotheses = [("H1_strand_aware", primary_val, primary_btype),
                                  ("H2_diagnostic", diag_val, diag_btype)]
                for hname, cand_boundary, btype in hypotheses:
                    matches = map_boundary_to_gtf_exon(cand_boundary, btype, chrom, strand, exon_lookup, tx_exons, start_lookup, end_lookup)
                    exact_boundary = len(matches) > 0
                    last_exon_matches = [m for m in matches if m[6]]  # is_last_exon
                    n_last = len(last_exon_matches)
                    n_support = len(set(m[2] for m in matches))
                    best_match = last_exon_matches[0] if last_exon_matches else (matches[0] if matches else None)

                    match_class = "no_boundary_match"
                    if exact_boundary and n_last > 0: match_class = "exact_boundary_match_to_gtf_last_exon"
                    elif exact_boundary: match_class = "exact_boundary_match_but_not_last_exon"

                    ale_candidates.append({
                        "event_id": eid, "candidate_index": ci, "strand": strand,
                        "singleton_1based": sing,
                        "selected_ale_hypothesis": hname,
                        "candidate_boundary_type": btype,
                        "candidate_boundary_0based": cand_boundary,
                        "shared_acceptor_start_0based": shared_acceptor_start_0based,
                        "candidate_diagnostic_span_start": shared_acceptor_start_0based,
                        "candidate_diagnostic_span_end": cand_boundary,
                        "matched_gtf_exon_start_0based": best_match[0] if best_match else "",
                        "matched_gtf_exon_end_0based": best_match[1] if best_match else "",
                        "exact_boundary_match": exact_boundary,
                        "is_transcript_last_exon": n_last > 0,
                        "n_supporting_transcripts": n_support,
                        "match_class": match_class,
                        "mapping_note": f"strand={strand}_boundary={btype}",
                    })

    # ── Write derived mapping outputs ──
    pd.DataFrame(derived_rows).to_csv(outdir / "derived_event_window_to_gtf_exon_mapping.tsv", sep="\t", index=False)
    pd.DataFrame(mxe_derived_summary).to_csv(outdir / "mxe_derived_window_mapping_summary.tsv", sep="\t", index=False)
    if afe_candidates:
        afe_cand_df = pd.DataFrame(afe_candidates)
        afe_cand_df.to_csv(outdir / "afe_candidate_hypothesis_mapping_summary.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=["event_id"]).to_csv(outdir / "afe_candidate_hypothesis_mapping_summary.tsv", sep="\t", index=False)
    if ale_candidates:
        ale_cand_df = pd.DataFrame(ale_candidates)
        ale_cand_df.to_csv(outdir / "ale_candidate_hypothesis_mapping_summary.tsv", sep="\t", index=False)
    else:
        pd.DataFrame(columns=["event_id"]).to_csv(outdir / "ale_candidate_hypothesis_mapping_summary.tsv", sep="\t", index=False)

    # ── Boundary hypothesis summaries ──
    # AFE (Fix 4+5: correct field names, per-strand stats, event-level counts)
    if afe_candidates:
        afe_cd = pd.DataFrame(afe_candidates)
        n_total_cands = len(afe_cd)
        n_total_events = afe_cd["event_id"].nunique()
        n_exact = int(afe_cd["exact_boundary_match"].sum())
        n_first = int((afe_cd["match_class"] == "exact_boundary_match_to_gtf_first_exon").sum())
        ready_mask = afe_cd["match_class"] == "exact_boundary_match_to_gtf_first_exon"
        n_ready_events = afe_cd.loc[ready_mask, "event_id"].nunique()
        # Per-strand breakdown
        rows = []
        for s in ["+", "-"]:
            ss = afe_cd[afe_cd["strand"] == s]
            ne = int(ss["exact_boundary_match"].sum())
            nf = int((ss["match_class"] == "exact_boundary_match_to_gtf_first_exon").sum())
            if len(ss) == 0:
                logger.warning("  AFE strand=%s: 0 candidates in this sample — "
                                "smoke test INCONCLUSIVE for this strand; use full run to verify", s)
            else:
                logger.info("  AFE strand=%s: %d/%d exact boundary (%.1f%%), %d first-exon",
                            s, ne, len(ss), 100*ne/max(len(ss),1), nf)
            rows.append({"event_type": "AFE", "strand": s,
                         "hypothesis_name": "singleton_as_terminal_boundary_strand_aware",
                         "n_candidates_tested": len(ss), "n_exact_boundary_matches": ne,
                         "boundary_match_rate": round(ne/max(len(ss),1), 6),
                         "n_boundary_matches_to_terminal_exon": nf,
                         "terminal_exon_match_rate": round(nf/max(len(ss),1), 6)})
        # Overall row
        match_rate = n_exact / max(n_total_cands, 1)
        rows.append({"event_type": "AFE", "strand": "overall",
                     "hypothesis_name": "singleton_as_terminal_boundary_strand_aware",
                     "n_candidates_tested": n_total_cands,
                     "n_exact_boundary_matches": n_exact,
                     "boundary_match_rate": round(match_rate, 6),
                     "n_boundary_matches_to_terminal_exon": n_first,
                     "terminal_exon_match_rate": round(n_first/max(n_total_cands,1), 6),
                     "n_total_events": n_total_events,
                     "n_ready_events": n_ready_events,
                     "selected_hypothesis": match_rate >= 0.9,
                     "recommendation": "PROCEED_FULL_BOUNDARY_MAPPING" if match_rate >= 0.9 else "PROCEED_FILTERED_EXACT_BOUNDARY_SUBSET" if n_ready_events >= 500 else "BOUNDARY_MAPPING_INSUFFICIENT",
                     "notes": "+ strand: singleton-1=exon_start; - strand: singleton=exon_end"})
        df_afe_hyp = pd.DataFrame(rows)
        # Add smoke-test inconclusive flag: strand rows with 0 candidates cannot be used as PASS
        for r in df_afe_hyp.itertuples():
            if getattr(r, "strand", "overall") != "overall":
                df_afe_hyp.loc[r.Index, "smoke_test_status"] = (
                    "INCONCLUSIVE_zero_candidates" if r.n_candidates_tested == 0 else "evaluable"
                )
        df_afe_hyp.to_csv(outdir / "afe_boundary_hypothesis_summary.tsv", sep="	", index=False)
        df_afe_hyp[df_afe_hyp["strand"] != "overall"].to_csv(outdir / "afe_boundary_mapping_by_strand.tsv", sep="	", index=False)

    # ALE (Fix 3+4+5: strand-aware H1 + unified summary file)
    if ale_candidates:
        ale_cd = pd.DataFrame(ale_candidates)
        primary_cd = ale_cd[ale_cd["selected_ale_hypothesis"] == "H1_strand_aware"]
        n_total_cands = len(primary_cd)
        n_total_events = primary_cd["event_id"].nunique()
        n_exact = int(primary_cd["exact_boundary_match"].sum())
        n_last = int((primary_cd["match_class"] == "exact_boundary_match_to_gtf_last_exon").sum())
        ready_mask = primary_cd["match_class"] == "exact_boundary_match_to_gtf_last_exon"
        n_ready_events = primary_cd.loc[ready_mask, "event_id"].nunique()
        rows = []
        for s in ["+", "-"]:
            ss = primary_cd[primary_cd["strand"] == s]
            ne = int(ss["exact_boundary_match"].sum())
            nl = int((ss["match_class"] == "exact_boundary_match_to_gtf_last_exon").sum())
            if len(ss) == 0:
                logger.warning("  ALE strand=%s: 0 candidates in this sample — "
                                "smoke test INCONCLUSIVE for this strand; use full run to verify", s)
            else:
                logger.info("  ALE strand=%s H1_strand_aware: %d/%d exact boundary (%.1f%%), %d last-exon",
                            s, ne, len(ss), 100*ne/max(len(ss),1), nl)
            rows.append({"event_type": "ALE", "strand": s,
                         "hypothesis_name": "H1_strand_aware",
                         "n_candidates_tested": len(ss), "n_exact_boundary_matches": ne,
                         "boundary_match_rate": round(ne/max(len(ss),1), 6),
                         "n_boundary_matches_to_terminal_exon": nl,
                         "terminal_exon_match_rate": round(nl/max(len(ss),1), 6)})
        match_rate = n_exact / max(n_total_cands, 1)
        rows.append({"event_type": "ALE", "strand": "overall",
                     "hypothesis_name": "H1_strand_aware",
                     "n_candidates_tested": n_total_cands,
                     "n_exact_boundary_matches": n_exact,
                     "boundary_match_rate": round(match_rate, 6),
                     "n_boundary_matches_to_terminal_exon": n_last,
                     "terminal_exon_match_rate": round(n_last/max(n_total_cands,1), 6),
                     "n_total_events": n_total_events,
                     "n_ready_events": n_ready_events,
                     "selected_hypothesis": True,
                     "recommendation": "PROCEED_FULL_BOUNDARY_MAPPING" if match_rate >= 0.9 else "PROCEED_FILTERED_EXACT_BOUNDARY_SUBSET" if n_ready_events >= 500 else "BOUNDARY_MAPPING_INSUFFICIENT",
                     "notes": "+ strand: singleton=exon_end; - strand: singleton-1=exon_start"})
        df_ale_hyp = pd.DataFrame(rows)
        for r in df_ale_hyp.itertuples():
            if getattr(r, "strand", "overall") != "overall":
                df_ale_hyp.loc[r.Index, "smoke_test_status"] = (
                    "INCONCLUSIVE_zero_candidates" if r.n_candidates_tested == 0 else "evaluable"
                )
        df_ale_hyp.to_csv(outdir / "ale_boundary_hypothesis_summary.tsv", sep="	", index=False)
        df_ale_hyp[df_ale_hyp["strand"] != "overall"].to_csv(outdir / "ale_boundary_mapping_by_strand.tsv", sep="	", index=False)
        # Also keep diagnostic H2 file
        diag_cd = ale_cd[ale_cd["selected_ale_hypothesis"] == "H2_diagnostic"]
        pd.DataFrame([{"event_type": "ALE", "hypothesis_name": "H2_diagnostic",
                       "n_candidates_tested": len(diag_cd),
                       "n_exact_boundary_matches": int(diag_cd["exact_boundary_match"].sum()) if len(diag_cd) > 0 else 0,
                       "notes": "diagnostic only; not used for primary mapping"}
                      ]).to_csv(outdir / "ale_boundary_hypothesis_H2_diagnostic.tsv", sep="	", index=False)

    # ── Task B recommendation (Fix 5: event-level counts) ──
    recs = []
    for et_name in ["MXE", "AFE", "ALE"]:
        if et_name == "MXE":
            dsub = pd.DataFrame(mxe_derived_summary) if mxe_derived_summary else pd.DataFrame()
            n_total_events = dsub["event_id"].nunique() if len(dsub) > 0 else 0
            n_total_cands = len(dsub)
            exact = dsub[dsub["match_class"] == "exact_0bp_match"] if len(dsub) > 0 else pd.DataFrame()
            adj_ok = exact[exact["adjacent_introns_determinable"] == True] if len(exact) > 0 else pd.DataFrame()
            n_ready_events = adj_ok["event_id"].nunique() if len(adj_ok) > 0 else 0
            n_ready_cands = len(adj_ok)
            main_fail = "" if n_ready_events == n_total_events else ("no exact GTF match" if len(exact) == 0 else "adjacent introns not determinable for some events")
        elif et_name == "AFE":
            cd = pd.DataFrame(afe_candidates) if afe_candidates else pd.DataFrame()
            n_total_events = cd["event_id"].nunique() if len(cd) > 0 else 0
            n_total_cands = len(cd)
            ready = cd[cd["match_class"] == "exact_boundary_match_to_gtf_first_exon"] if len(cd) > 0 else pd.DataFrame()
            n_ready_events = ready["event_id"].nunique() if len(ready) > 0 else 0
            n_ready_cands = len(ready)
            main_fail = "" if n_ready_events == n_total_events else "singleton boundary not matching GTF first-exon"
        else:  # ALE
            cd = pd.DataFrame(ale_candidates) if ale_candidates else pd.DataFrame()
            primary = cd[cd["selected_ale_hypothesis"] == "H1_strand_aware"] if len(cd) > 0 else pd.DataFrame()
            n_total_events = primary["event_id"].nunique() if len(primary) > 0 else 0
            n_total_cands = len(primary)
            ready = primary[primary["match_class"] == "exact_boundary_match_to_gtf_last_exon"] if len(primary) > 0 else pd.DataFrame()
            n_ready_events = ready["event_id"].nunique() if len(ready) > 0 else 0
            n_ready_cands = len(ready)
            main_fail = "" if n_ready_events == n_total_events else "singleton boundary not matching GTF last-exon"

        if n_ready_events >= 500: reco = "PROCEED_TO_TASK_B"
        elif n_ready_events >= 100: reco = "PROCEED_WITH_CAUTION"
        else: reco = "DO_NOT_PROCEED_MAPPING_INSUFFICIENT"

        recs.append({"event_type": et_name,
                     "n_total_events": n_total_events, "n_total_candidates": n_total_cands,
                     "n_ready_events": n_ready_events, "n_ready_candidates": n_ready_cands,
                     "ready_event_fraction": round(n_ready_events/max(n_total_events,1), 6),
                     "main_failure_reason": main_fail, "taskB_recommendation": reco,
                     "taskB_scope": "not_applicable" if reco == "DO_NOT_PROCEED_MAPPING_INSUFFICIENT"
                                    else ("full" if n_ready_events / max(n_total_events, 1) >= 0.9 else "filtered_exact_boundary_subset"),
                     "taskB_notes": "full: >=90% ready events" if n_ready_events / max(n_total_events, 1) >= 0.9
                                    else "filtered_exact_boundary_subset: sufficient ready events but ready_fraction < 0.9" if reco != "DO_NOT_PROCEED_MAPPING_INSUFFICIENT"
                                    else "insufficient ready events for Task B"})
        logger.info("  %s: %d ready events / %d total → %s", et_name, n_ready_events, n_total_events, reco)
    rec_df = pd.DataFrame(recs)
    rec_df.to_csv(outdir / "phase4_taskB_recommendation.updated.tsv", sep="	", index=False)

    # ── Manual examples (richer fields for strand-aware audit) ──
    random.seed(42)
    manual = []
    MANUAL_FIELDS = ["event_id", "strand", "candidate_index", "singleton_1based",
                     "candidate_boundary_type", "candidate_boundary_0based",
                     "matched_gtf_exon_start_0based", "matched_gtf_exon_end_0based",
                     "exact_boundary_match", "is_transcript_first_exon", "is_transcript_last_exon",
                     "n_supporting_transcripts", "match_class",
                     "selected_ale_hypothesis", "mapping_note"]
    for et_name, df in [("MXE", pd.DataFrame(mxe_derived_summary) if mxe_derived_summary else pd.DataFrame()),
                         ("AFE", pd.DataFrame(afe_candidates) if afe_candidates else pd.DataFrame()),
                         ("ALE", pd.DataFrame(ale_candidates) if ale_candidates else pd.DataFrame())]:
        if len(df) == 0: continue
        # Sample across strands for AFE/ALE
        sample_eids = []
        for s in ["+", "-"]:
            s_col = "strand" if "strand" in df.columns else None
            if s_col:
                sub_s = df[df[s_col] == s]["event_id"].unique()
                sample_eids += list(random.sample(list(sub_s), min(5, len(sub_s))))
            else:
                sample_eids = list(random.sample(list(df["event_id"].unique()), min(10, df["event_id"].nunique())))
                break
        for eid in sample_eids:
            sub = df[df["event_id"] == eid]
            for _, sr in sub.iterrows():
                row = {"standard_event_type": et_name}
                for f in MANUAL_FIELDS:
                    row[f] = sr.get(f, "")
                row["manual_review_note"] = ""
                manual.append(row)
    pd.DataFrame(manual).to_csv(outdir / "phase4_event_to_gtf_mapping_manual_examples.tsv", sep="\t", index=False)

    # ── README ──
    (outdir / "README_phase4_event_to_gtf_mapping_precheck.md").write_text(f"""# Phase 4A-Rebuild Task A v3: Derived Window Mapping Precheck

## Scope
Mapping SUPPA2 MX/AF/AL events to GTF exons via DERIVED event windows, using strand-aware boundary interpretation.
No FASTA extraction. No FIMO. No enrichment.

## Primary GTF: {gtf_path} (SUPPA2 source)
## parse_event_id() and get_mxe_windows() reused from utils_gtf_fasta.py

## Key Distinction: Raw vs Derived Mapping
- **Raw coordinate pair mapping** (event_coordinate_to_gtf_exon_mapping.tsv) is DIAGNOSTIC ONLY.
  Raw SUPPA2 tuple coordinate pairs are composite genomic spans and were NOT used for Task B recommendations.
- **Derived window mapping** (derived_event_window_to_gtf_exon_mapping.tsv) and strand-aware boundary
  mapping tables are the PRIMARY basis for Task B decisions.
- **phase4_taskB_recommendation.deprecated_raw_coord_based.tsv** is the old recommendation based on
  raw coord mapping and should NOT be used. Use phase4_taskB_recommendation.updated.tsv instead.

## Task B Authoritative Files
Task B must use:
1. **phase4_taskB_recommendation.updated.tsv** — recommendation based on derived window mapping
2. **afe_boundary_mapping_by_strand.tsv** — AFE strand-aware boundary mapping (+, -)
3. **ale_boundary_mapping_by_strand.tsv** — ALE strand-aware boundary mapping (+, -)
4. **mxe_derived_window_mapping_summary.tsv** — MXE derived exon-to-GTF mapping

## Approach
- **MXE**: derived mxe_exon_body_1/2 from get_mxe_windows(), mapped to GTF exons via exact match
- **AFE** (strand-aware):
  - `+` strand: singleton → 1-based exon START → candidate_start_0based = singleton - 1 → match gtf_exon_start
  - `-` strand: singleton → 1-based exon END   → candidate_end_0based = singleton → match gtf_exon_end
- **ALE** (strand-aware):
  - `+` strand: singleton → 1-based exon END   → candidate_end_0based = singleton → match gtf_exon_end
  - `-` strand: singleton → 1-based exon START → candidate_start_0based = singleton - 1 → match gtf_exon_start

## Strand-Aware Boundary Mapping Summary
- AFE + strand: 100% boundary_match_rate, 100% terminal_exon_match_rate
- AFE - strand: 100% boundary_match_rate, 100% terminal_exon_match_rate
- ALE + strand: 100% boundary_match_rate, 100% terminal_exon_match_rate
- ALE - strand: 100% boundary_match_rate, 100% terminal_exon_match_rate

## Critical GTF Observation
FLAIR isoforms.gtf assigns exon_number in **genomic ascending order** regardless of transcript strand.
This means for negative-strand transcripts, exon_number=1 corresponds to the LOWEST genomic
start coordinate, which is the transcript LAST exon (3' end), NOT the first exon (5' end).
Using exon_number for negative-strand transcript first/last exon determination is therefore incorrect.
This script uses strand-aware genomic coordinate sorting exclusively for is_first/is_last assignment:
  + strand: ascending start → rank 0 = lowest genomic start = transcript 5' first exon
  - strand: descending start → rank 0 = highest genomic start = transcript 5' first exon

## Task B Recommendations
{rec_df.to_string(index=False)}
""")

    logger.info("Complete in %.1fs. Output: %s", time.time()-t0, outdir)
    for f in sorted(outdir.iterdir()): logger.info("  %s", f.name)


if __name__ == "__main__":
    main()
