#!/usr/bin/env python3
"""Build the observed DRS splice-junction table for AlphaGenome scoring.

Purpose:
  Derive observed splice junctions from SUPPA2 event coordinates and
  isoforms.gtf, then annotate them against GENCODE reference junctions and
  event-expression summaries.

Required inputs:
  --root containing isoforms.gtf and mergeEvents.ioe,
  --event-expression-summary from script 02, and --gencode-junctions from
  script 00.

Main outputs:
  drs_event_junctions.tsv, event_junction_count_distribution.tsv,
  suppa_event_id_format_audit.tsv, suppa_event_id_format_summary.json, and
  drs_junction_table_summary.json in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only builds local DRS
  observed-junction inputs.

Coordinate note:
  GTF uses 1-based closed intervals. The script converts to 0-based
  half-open intervals:
    exon_start_0based = GTF_start - 1
    exon_end_0based   = GTF_end

  SUPPA2 event_id coordinates are 0-based and require no conversion.

Event junction building logic (v2, corrected):
  1. SE/RI/MX/AF/AL: junctions derived ONLY from SUPPA2 event_id parsing.
     Never add all alternative transcript junctions.
  2. A3/A5: extract anchor splice-site from event_id, filter transcript junctions
     that hit the anchor. Never add all alternative transcript junctions.
  3. transcript_fallback: only when event_id parsing AND anchor filtering both fail.
     Uses alt_specific_junctions = alt_junctions - non_alt_junctions
     (NOT alt_junctions - total_junctions, since total_transcripts includes alt).
  4. Two-layer status reporting.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd


PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 20)} | {"chrX", "chrY"}
ATTR_RE = re.compile(r'(\S+)\s+"([^"]*)"')

# Expected upper bounds for junctions per event (warnings only, not hard filters)
EXPECTED_JUNCTION_BOUNDS = {
    "SE": 3,   # incl path 2 + skip path 1
    "RI": 1,   # 1 spliced junction
    "A3": 2,   # 2 alt acceptor-related
    "A5": 2,   # 2 alt donor-related
    "MX": 4,   # ~4 mutually exclusive
    "AF": 2,   # 2 alt first exon
    "AL": 2,   # 2 alt last exon
}


def parse_gtf_attributes(attr_str: str) -> dict[str, str]:
    result = {}
    for key, val in ATTR_RE.findall(attr_str):
        result[key] = val
    return result


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


# ── SUPPA2 event_id parsers ──

def get_event_type(event_id: str) -> str:
    """Extract event_type from SUPPA2 event_id."""
    eid = str(event_id)
    for et in ["SE", "A5", "A3", "RI", "MX", "AF", "AL"]:
        if f";{et}:" in eid or f"_{et}_" in eid:
            return et
    return ""


def tokenize_suppa_event_id(event_id: str, event_type: str) -> Optional[dict[str, Any]]:
    """Tokenize SUPPA2 event_id into gene_id, chrom, coords, strand.

    Handles both ;ET: and _ET_ separator formats, and mixed `:`/`-` separators.
    All SUPPA2 coordinates are 0-based.
    """
    eid = str(event_id).strip()
    semicolon_pat = f";{event_type}:"
    underscore_pat = f"_{event_type}_"

    if semicolon_pat in eid:
        gene_id, remainder = eid.split(semicolon_pat, 1)
        remainder = event_type + ":" + remainder
    elif underscore_pat in eid:
        gene_id, remainder = eid.split(underscore_pat, 1)
        remainder = event_type + "_" + remainder
    else:
        return None

    if remainder.startswith(event_type + ":"):
        rest = remainder[len(event_type) + 1:]
    elif remainder.startswith(event_type + "_"):
        rest = remainder[len(event_type) + 1:]
    else:
        return None

    tokens = rest.split(":")
    if len(tokens) < 2:
        return None

    chrom = tokens[0]
    if not chrom.startswith("chr"):
        for t in tokens:
            if t.startswith("chr") and len(t) <= 6:
                chrom = t
                tokens = [x for x in tokens if x != chrom]
                break

    coords = []
    strand_val = "+"
    for token in tokens[1:]:
        token = token.strip()
        if token in ("+", "-"):
            strand_val = token
            continue
        parts = token.split("-")
        for p in parts:
            try:
                coords.append(int(p.strip()))
            except ValueError:
                pass

    if not coords:
        return None

    return {
        "gene_id": gene_id.strip(),
        "chrom": chrom if chrom else "",
        "strand": strand_val,
        "coords": coords,
    }


def extract_full_junctions_from_event_id(
    event_id: str, event_type: str
) -> tuple[list[dict[str, Any]], str]:
    """Extract complete junction coordinates from SUPPA2 event_id.

    Returns (junctions_list, extraction_status).
    Only for event types where coordinates fully define junctions: SE, RI, MX, AF, AL.

    SUPPA2 coordinates are 0-based.
    """
    parsed = tokenize_suppa_event_id(event_id, event_type)
    if parsed is None:
        return [], "parse_failed"

    chrom = parsed["chrom"]
    strand_val = parsed["strand"]
    coords = parsed["coords"]
    junctions = []

    try:
        if event_type == "SE":
            # upstreamExon(S-E), skippedExon(S-E), [downstreamExon(S-E)]
            if len(coords) >= 4:
                ue_s, ue_e = coords[0], coords[1]
                se_s, se_e = coords[2], coords[3]
                # Junction 1: upstream_end -> skipped_start (inclusion)
                if ue_e < se_s:
                    junctions.append({"intron_start_0based": ue_e, "intron_end_0based": se_s,
                                      "chrom": chrom, "strand": strand_val})
                # Junction 2: skipped_end -> downstream_start (if downstream present)
                if len(coords) >= 6:
                    de_s, de_e = coords[4], coords[5]
                    if se_e < de_s:
                        junctions.append({"intron_start_0based": se_e, "intron_end_0based": de_s,
                                          "chrom": chrom, "strand": strand_val})
                    # Skipping junction: upstream_end -> downstream_start
                    if ue_e < de_s:
                        junctions.append({"intron_start_0based": ue_e, "intron_end_0based": de_s,
                                          "chrom": chrom, "strand": strand_val})

        elif event_type == "RI":
            # exonUpStart, intronStart, intronEnd, exonDownEnd
            if len(coords) >= 4:
                i_s = coords[1]  # intron start
                i_e = coords[2]  # intron end
                if i_s < i_e:
                    junctions.append({"intron_start_0based": i_s, "intron_end_0based": i_e,
                                      "chrom": chrom, "strand": strand_val})

        elif event_type == "MX":
            # exon1(S-E), exon2(S-E), upExon(S-E), downExon(S-E)
            if len(coords) >= 8:
                e1_s, e1_e = coords[0], coords[1]
                e2_s, e2_e = coords[2], coords[3]
                up_s, up_e = coords[4], coords[5]
                dn_s, dn_e = coords[6], coords[7]
                for e_s, e_e in [(e1_s, e1_e), (e2_s, e2_e)]:
                    if up_e < e_s:
                        junctions.append({"intron_start_0based": up_e, "intron_end_0based": e_s,
                                          "chrom": chrom, "strand": strand_val})
                    if e_e < dn_s:
                        junctions.append({"intron_start_0based": e_e, "intron_end_0based": dn_s,
                                          "chrom": chrom, "strand": strand_val})

        elif event_type == "AF":
            # firstExon1(S-E), firstExon2(S-E), commonExon(S-E)
            if len(coords) >= 6:
                fe1_s, fe1_e = coords[0], coords[1]
                fe2_s, fe2_e = coords[2], coords[3]
                ce_s, ce_e = coords[4], coords[5]
                if fe1_e < ce_s:
                    junctions.append({"intron_start_0based": fe1_e, "intron_end_0based": ce_s,
                                      "chrom": chrom, "strand": strand_val})
                if fe2_e < ce_s:
                    junctions.append({"intron_start_0based": fe2_e, "intron_end_0based": ce_s,
                                      "chrom": chrom, "strand": strand_val})

        elif event_type == "AL":
            # commonExon(S-E), lastExon1(S-E), lastExon2(S-E)
            if len(coords) >= 6:
                ce_s, ce_e = coords[0], coords[1]
                le1_s, le1_e = coords[2], coords[3]
                le2_s, le2_e = coords[4], coords[5]
                if ce_e < le1_s:
                    junctions.append({"intron_start_0based": ce_e, "intron_end_0based": le1_s,
                                      "chrom": chrom, "strand": strand_val})
                if ce_e < le2_s:
                    junctions.append({"intron_start_0based": ce_e, "intron_end_0based": le2_s,
                                      "chrom": chrom, "strand": strand_val})
    except (ValueError, IndexError):
        return [], "parse_failed"

    if junctions:
        return junctions, "full_junction_extracted"
    return [], "no_junction_extracted"


def extract_a3_a5_anchors(event_id: str, event_type: str) -> Optional[dict[str, Any]]:
    """Extract alternative splice-site anchor coordinates from A3/A5 event_id.

    A5: shortExonStart-altSite : longExonStart-commonSite
        altSite is the alternative donor site boundary
    A3: shortExonStart-altSite : longExonStart-commonSite
        altSite is the alternative acceptor site boundary

    Returns dict with 'alt_sites' list of 0-based positions that define
    the alternative splice boundaries.
    """
    parsed = tokenize_suppa_event_id(event_id, event_type)
    if parsed is None:
        return None

    coords = parsed["coords"]
    if len(coords) < 4:
        return None

    # For A5: shortExon(S-E), longExon(S-E)
    # The alternative site is where the short exon ends (alt donor) vs long exon ends (common)
    # Junction around alt site: upstream → altSite, altSite → downstream
    # For A3: shortExon(S-E), longExon(S-E)
    # Alternative site is where short exon starts (alt acceptor) vs long exon starts (common)
    # Junction around alt site: upstream → altSite, altSite → downstream

    s1, e1 = coords[0], coords[1]  # short exon
    s2, e2 = coords[2], coords[3]  # long exon

    if event_type == "A5":
        # Alternative donor: short exon end and long exon end are different
        alt_site = min(e1, e2)  # the alternative donor (shorter exon)
        common_site = max(e1, e2)  # the common donor (longer exon)
        # Junction boundaries: donor is at alt_site
        anchors = [alt_site, common_site]
    else:  # A3
        # Alternative acceptor: short exon start and long exon start differ
        alt_site = max(s1, s2)  # the alternative acceptor (shorter exon starts later)
        common_site = min(s1, s2)  # the common acceptor (longer exon starts earlier)
        anchors = [alt_site, common_site]

    return {
        "chrom": parsed["chrom"],
        "strand": parsed["strand"],
        "alt_sites": anchors,
    }


def filter_junctions_by_anchors(
    junctions: list[dict[str, Any]],
    anchors: dict[str, Any],
    event_type: str,
) -> list[dict[str, Any]]:
    """Filter transcript junctions to only those hitting event-specific anchor sites.

    For A5: junction donor (intron_start on + strand, intron_end on - strand)
            must match one of the alt_sites.
    For A3: junction acceptor (intron_end on + strand, intron_start on - strand)
            must match one of the alt_sites.
    """
    alt_sites = set(anchors["alt_sites"])
    chrom = anchors["chrom"]
    strand = anchors["strand"]
    filtered = []

    for j in junctions:
        if j.get("chrom", "") != chrom or j.get("strand", "") != strand:
            continue

        if event_type == "A5":
            # Check donor boundary
            if strand == "+":
                boundary = j["intron_start_0based"]
            else:
                boundary = j["intron_end_0based"]
        else:  # A3
            # Check acceptor boundary
            if strand == "+":
                boundary = j["intron_end_0based"]
            else:
                boundary = j["intron_start_0based"]

        if boundary in alt_sites:
            filtered.append(j)

    return filtered


def build_transcript_junctions(gtf_path: Path) -> dict[str, list[dict[str, Any]]]:
    """Parse isoforms.gtf and extract splice junctions per transcript (0-based half-open).

    GTF uses 1-based closed intervals. We convert to 0-based half-open intervals by
    subtracting 1 from start and keeping end unchanged.
    """
    tx_exons: dict[str, list[dict]] = defaultdict(list)
    tx_junctions: dict[str, list[dict]] = defaultdict(list)

    for chunk in pd.read_csv(
        gtf_path, sep="\t", comment="#", header=None,
        names=["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"],
        dtype=str, chunksize=500000,
    ):
        exons = chunk[chunk["feature"] == "exon"].copy()
        exons["start"] = pd.to_numeric(exons["start"], errors="coerce")
        exons["end"] = pd.to_numeric(exons["end"], errors="coerce")

        for _, r in exons.iterrows():
            chrom = str(r["seqname"])
            if chrom not in PRIMARY_CHROMS:
                continue
            attrs = parse_gtf_attributes(str(r["attributes"]))
            tid = attrs.get("transcript_id", "")
            if not tid:
                continue
            tx_exons[tid].append({
                "chrom": chrom,
                "strand": str(r["strand"]),
                "exon_start_0based": int(r["start"]) - 1,  # GTF 1-based → 0-based
                "exon_end_0based": int(r["end"]),           # GTF end unchanged
            })

    for tid, exons in tx_exons.items():
        exons_sorted = sorted(exons, key=lambda e: (e["chrom"], e["exon_start_0based"]))
        for i in range(len(exons_sorted) - 1):
            e1 = exons_sorted[i]
            e2 = exons_sorted[i + 1]
            if e1["chrom"] != e2["chrom"]:
                continue
            intron_start = e1["exon_end_0based"]
            intron_end = e2["exon_start_0based"]
            if intron_end > intron_start:
                tx_junctions[tid].append({
                    "chrom": e1["chrom"],
                    "strand": e1["strand"],
                    "intron_start_0based": intron_start,
                    "intron_end_0based": intron_end,
                })

    return dict(tx_junctions)


def get_junction_key_set(tx_ids: set[str], tx_junctions: dict[str, list[dict]],
                         tx_junction_keys: dict[str, set]) -> set:
    """Get the set of junction keys (chrom, strand, start, end) for a set of transcript IDs."""
    result = set()
    for tid in tx_ids:
        tid = tid.strip()
        if tid in tx_junction_keys:
            result.update(tx_junction_keys[tid])
    return result


def audit_event_ids(ioe: pd.DataFrame, outdir: Path) -> None:
    """Audit SUPPA2 event_id format parse success rate."""
    all_events = set(ioe["event_id"].astype(str))
    event_types = {}
    for eid in all_events:
        et = get_event_type(eid)
        event_types.setdefault(et, []).append(eid)

    audit_rows = []
    summary = {
        "n_total_events": len(all_events),
        "n_event_types_found": len(event_types),
        "event_types": {},
    }

    for et, eids in sorted(event_types.items()):
        n = len(eids)
        parsed_ok = 0
        examples_ok = []
        examples_fail = []
        for eid in eids:
            parsed = tokenize_suppa_event_id(eid, et)
            if parsed is not None:
                parsed_ok += 1
                if len(examples_ok) < 3:
                    examples_ok.append(eid)
            else:
                if len(examples_fail) < 3:
                    examples_fail.append(eid)

        frac = parsed_ok / n if n > 0 else 0
        warning = frac < 0.8
        summary["event_types"][et] = {
            "n_events": n, "n_parse_success": parsed_ok,
            "n_parse_failed": n - parsed_ok,
            "parse_success_fraction": round(frac, 4),
            "warning_use_transcript_fallback": warning,
        }
        audit_rows.append({
            "event_type": et, "n_events": n,
            "n_parse_success": parsed_ok, "n_parse_failed": n - parsed_ok,
            "parse_success_fraction": round(frac, 4),
            "example_success_event_ids": ";".join(examples_ok),
            "example_failed_event_ids": ";".join(examples_fail),
        })

    pd.DataFrame(audit_rows).to_csv(outdir / "suppa_event_id_format_audit.tsv", sep="\t", index=False)
    with open(outdir / "suppa_event_id_format_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2, ensure_ascii=False)
    log_time(f"SUPPA event_id audit: {len(all_events)} events, {len(event_types)} types")


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 2: Build DRS junction table (v2)")
    parser.add_argument("--root", required=True, type=Path, help="Root data directory")
    parser.add_argument("--event-expression-summary", required=True, type=Path)
    parser.add_argument("--gencode-junctions", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args(argv)

    root = args.root
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Load inputs ──
    log_time("Loading IOE...")
    ioe = pd.read_csv(root / "mergeEvents.ioe", sep="\t", dtype=str, skiprows=6)
    ioe.columns = ["seqname", "gene_id", "event_id", "alternative_transcripts", "total_transcripts"]

    log_time("Loading candidate events...")
    candidates = pd.read_csv(root / "candidate_events_for_alphagenome_whole_gene.tsv", sep="\t", dtype=str)
    candidate_ids = set(candidates["event_id"].astype(str))

    log_time("Loading event expression summary...")
    expr_summary = pd.read_csv(args.event_expression_summary, sep="\t", dtype=str)

    log_time("Loading GENCODE annotated junctions...")
    gencode = pd.read_csv(args.gencode_junctions, sep="\t")

    # ── Audit SUPPA2 event_id format ──
    log_time("Auditing SUPPA2 event_id formats...")
    audit_event_ids(ioe, outdir)

    # ── Parse isoforms.gtf → transcript junctions ──
    log_time("Parsing isoforms.gtf for transcript exon junctions...")
    gtf_path = root / "isoforms.gtf"
    tx_junctions = build_transcript_junctions(gtf_path)
    log_time(f"Parsed junctions for {len(tx_junctions)} transcripts")

    # Pre-build junction key sets per transcript for fast lookups
    tx_junction_keys: dict[str, set] = {}
    for tid, juncs in tx_junctions.items():
        tx_junction_keys[tid] = {(j["chrom"], j["strand"], j["intron_start_0based"], j["intron_end_0based"]) for j in juncs}

    # ── Build DRS event junction table ──
    log_time("Building DRS event junction table...")

    ioe_filtered = ioe[ioe["event_id"].isin(candidate_ids)].copy()
    log_time(f"Processing {len(ioe_filtered)} candidate events...")

    all_junction_rows = []
    junction_counter = 0

    # Per-event junction count stats
    event_junction_stats = []
    source_stats: dict[str, int] = defaultdict(int)
    extraction_stats: dict[str, int] = defaultdict(int)

    for _, row in ioe_filtered.iterrows():
        event_id = str(row["event_id"])
        gene_id = str(row["gene_id"])
        event_type = get_event_type(event_id)
        chrom = str(row["seqname"])
        if chrom not in PRIMARY_CHROMS:
            continue

        event_id_parse_status = "failed"
        event_junction_source = ""
        event_junction_extraction_status = ""

        # Parse transcript sets
        alt_txs = set(t.strip() for t in str(row["alternative_transcripts"]).split(",") if t.strip())
        total_txs = set(t.strip() for t in str(row["total_transcripts"]).split(",") if t.strip())
        non_alt_txs = total_txs - alt_txs  # non-alternative transcripts

        # Get junction sets
        alt_junction_keys = get_junction_key_set(alt_txs, tx_junctions, tx_junction_keys)
        total_junction_keys = get_junction_key_set(total_txs, tx_junctions, tx_junction_keys)
        non_alt_junction_keys = get_junction_key_set(non_alt_txs, tx_junctions, tx_junction_keys)

        # Derived junction sets
        alt_specific_keys = alt_junction_keys - non_alt_junction_keys
        non_alt_specific_keys = non_alt_junction_keys - alt_junction_keys
        symmetric_diff_keys = alt_specific_keys | non_alt_specific_keys

        collected_junction_keys = set()
        sources = []

        # ── Strategy 1A: Anchor-filtered (A3, A5) ──
        if event_type in ("A3", "A5"):
            anchors = extract_a3_a5_anchors(event_id, event_type)
            if anchors is None:
                event_id_parse_status = "failed"
            else:
                event_id_parse_status = "parsed"
                total_junc_list = [{"intron_start_0based": k[2], "intron_end_0based": k[3],
                                    "chrom": k[0], "strand": k[1]} for k in total_junction_keys]
                anchor_filtered = filter_junctions_by_anchors(total_junc_list, anchors, event_type)

                if anchor_filtered:
                    event_junction_extraction_status = "anchor_filtered_transcript_junctions"
                    event_junction_source = "anchor_filtered_transcript_junction"
                    for j in anchor_filtered:
                        key = (j["chrom"], j["strand"], j["intron_start_0based"], j["intron_end_0based"])
                        collected_junction_keys.add(key)
                    sources.append(event_junction_source)
                else:
                    event_junction_extraction_status = "anchor_filter_failed_no_match"
                    event_junction_source = ""

        # ── Strategy 1B: Transcript symmetric difference (SE, RI, MX, AF, AL) ──
        else:
            event_id_parse_status = "parsed"  # event_id is parseable but not used for coordinates
            if symmetric_diff_keys:
                event_junction_extraction_status = "transcript_symmetric_difference"
                event_junction_source = "transcript_symmetric_difference"
                collected_junction_keys = symmetric_diff_keys.copy()
                sources.append(event_junction_source)
            else:
                event_junction_extraction_status = "symmetric_difference_empty"
                event_junction_source = ""

        # ── Fallback order for SE/RI/MX/AF/AL ──
        if not collected_junction_keys and event_type not in ("A3", "A5"):
            # Fallback 1: alt_specific_junctions
            if alt_specific_keys:
                event_junction_extraction_status = "alt_specific_junctions"
                event_junction_source = "alt_specific_junctions"
                collected_junction_keys = alt_specific_keys.copy()
                sources.append(event_junction_source)
            # Fallback 2: transcript_fallback (all alt_junctions)
            elif alt_junction_keys:
                event_junction_extraction_status = "transcript_fallback"
                event_junction_source = "transcript_fallback"
                collected_junction_keys = alt_junction_keys.copy()
                sources.append(event_junction_source)
            else:
                event_junction_extraction_status = "failed"
                event_junction_source = "failed"

        # ── Fallback for A3/A5 if anchor filtering failed ──
        if not collected_junction_keys and event_type in ("A3", "A5"):
            if alt_specific_keys:
                event_junction_extraction_status = "alt_specific_junctions"
                event_junction_source = "alt_specific_junctions"
                collected_junction_keys = alt_specific_keys.copy()
                sources.append(event_junction_source)
            elif alt_junction_keys:
                event_junction_extraction_status = "transcript_fallback"
                event_junction_source = "transcript_fallback"
                collected_junction_keys = alt_junction_keys.copy()
                sources.append(event_junction_source)
            else:
                event_junction_extraction_status = "failed"
                event_junction_source = "failed"

        # Final check
        if not collected_junction_keys:
            event_junction_extraction_status = "failed"
            event_junction_source = "failed"

        # Track stats
        if event_id_parse_status:
            source_stats[f"parse_{event_id_parse_status}"] += 1
        if event_junction_source:
            extraction_stats[event_junction_source] += 1
        if event_junction_extraction_status:
            extraction_stats[event_junction_extraction_status] += 1

        # ── Create junction rows ──
        for jk in collected_junction_keys:
            junction_counter += 1
            c, s, i_start, i_end = jk
            i_len = i_end - i_start
            donor = i_start if s == "+" else i_end
            acceptor = i_end if s == "+" else i_start

            all_junction_rows.append({
                "junction_id": f"DRS_JUNC_{junction_counter:08d}",
                "event_id": event_id,
                "gene_id": gene_id,
                "locus_id": f"{gene_id}|{c}|{s}",
                "event_type": event_type,
                "chrom": c,
                "strand": s,
                "intron_start_0based": i_start,
                "intron_end_0based": i_end,
                "intron_length": i_len,
                "donor_boundary_0based": donor,
                "acceptor_boundary_0based": acceptor,
                "event_junction_source": sources[0] if sources else "failed",
                "event_id_parse_status": event_id_parse_status,
                "event_junction_extraction_status": event_junction_extraction_status,
            })

        # Per-event stats
        n_juncs = len(collected_junction_keys)
        upper_bound = EXPECTED_JUNCTION_BOUNDS.get(event_type, 10)
        event_junction_stats.append({
            "event_id": event_id,
            "event_type": event_type,
            "event_junction_source": event_junction_source,
            "event_id_parse_status": event_id_parse_status,
            "event_junction_extraction_status": event_junction_extraction_status,
            "n_junctions_for_event": n_juncs,
            "expected_junction_upper_bound": upper_bound,
            "exceeds_expected_upper_bound": n_juncs > upper_bound,
            "warning_message": f"n_junctions={n_juncs} exceeds upper_bound={upper_bound} for {event_type}"
            if n_juncs > upper_bound else "",
        })

        if junction_counter % 200000 == 0:
            log_time(f"  Built {junction_counter} junctions from events...")

    drs_junctions = pd.DataFrame(all_junction_rows)
    log_time(f"DRS junction table: {len(drs_junctions)} junctions for {drs_junctions['event_id'].nunique()} events")

    # ── Annotate against GENCODE ──
    log_time("Annotating junctions against GENCODE...")
    gencode_keys = set()
    gencode_info: dict[tuple, dict] = {}
    for _, gr in gencode.iterrows():
        key = (str(gr["chrom"]), str(gr["strand"]), int(gr["intron_start_0based"]), int(gr["intron_end_0based"]))
        gencode_keys.add(key)
        gencode_info[key] = {
            "annotated_gene_names": str(gr.get("annotated_gene_names", "")),
            "annotated_transcript_types": str(gr.get("annotated_transcript_types", "")),
            "any_protein_coding_transcript": bool(gr.get("any_protein_coding_transcript", False)),
            "any_basic_tag": bool(gr.get("any_basic_tag", False)),
        }

    anno_class = []
    for _, jr in drs_junctions.iterrows():
        key = (str(jr["chrom"]), str(jr["strand"]), int(jr["intron_start_0based"]), int(jr["intron_end_0based"]))
        if key in gencode_keys:
            info = gencode_info[key]
            anno_class.append({
                "junction_id": jr["junction_id"],
                "is_gencode_annotated_junction": True,
                "junction_annotation_class": "gencode_annotated",
                "annotated_gene_names": info["annotated_gene_names"],
                "annotated_transcript_types": info["annotated_transcript_types"],
                "any_protein_coding_transcript": info["any_protein_coding_transcript"],
                "any_basic_tag": info["any_basic_tag"],
            })
        else:
            anno_class.append({
                "junction_id": jr["junction_id"],
                "is_gencode_annotated_junction": False,
                "junction_annotation_class": "drs_novel",
                "annotated_gene_names": "",
                "annotated_transcript_types": "",
                "any_protein_coding_transcript": False,
                "any_basic_tag": False,
            })

    anno_df = pd.DataFrame(anno_class)
    drs_junctions = drs_junctions.merge(anno_df, on="junction_id", how="left")

    # ── Add expression info ──
    expr_cols = ["event_id", "max_event_total_TPM", "max_event_alt_TPM", "PSI_range_expr_qualified"]
    if all(c in expr_summary.columns for c in expr_cols):
        expr_sub = expr_summary[expr_cols].copy()
        expr_sub["event_id"] = expr_sub["event_id"].astype(str)
        expr_sub = expr_sub.rename(columns={
            "max_event_total_TPM": "event_total_TPM_max",
            "max_event_alt_TPM": "event_alt_TPM_max",
        })
        drs_junctions = drs_junctions.merge(expr_sub, on="event_id", how="left")

    # ── Output ──
    cols = [
        "junction_id", "event_id", "gene_id", "locus_id", "event_type",
        "chrom", "strand", "intron_start_0based", "intron_end_0based", "intron_length",
        "donor_boundary_0based", "acceptor_boundary_0based",
        "event_junction_source", "event_id_parse_status", "event_junction_extraction_status",
        "is_gencode_annotated_junction", "junction_annotation_class",
        "annotated_gene_names", "annotated_transcript_types",
        "any_protein_coding_transcript", "any_basic_tag",
        "event_total_TPM_max", "event_alt_TPM_max", "PSI_range_expr_qualified",
    ]
    drs_junctions = drs_junctions[[c for c in cols if c in drs_junctions.columns]]
    drs_junctions.to_csv(outdir / "drs_event_junctions.tsv", sep="\t", index=False)

    # ── Event junction count distribution ──
    stats_df = pd.DataFrame(event_junction_stats)
    stats_df.to_csv(outdir / "event_junction_count_distribution.tsv", sep="\t", index=False)

    # Compute distribution stats
    n_events = len(stats_df)
    n_juncs_total = int(stats_df["n_junctions_for_event"].sum())
    juncs_per_event = stats_df["n_junctions_for_event"]
    events_gt_10 = int((juncs_per_event > 10).sum())
    events_gt_20 = int((juncs_per_event > 20).sum())
    events_gt_50 = int((juncs_per_event > 50).sum())
    n_exceed = int(stats_df["exceeds_expected_upper_bound"].sum())

    # Per-event-type stats
    et_junc_stats = {}
    for et in sorted(stats_df["event_type"].unique()):
        et_df = stats_df[stats_df["event_type"] == et]
        et_n_juncs = et_df["n_junctions_for_event"]
        et_bound = EXPECTED_JUNCTION_BOUNDS.get(et, 10)
        et_exceed = int((et_df["n_junctions_for_event"] > et_bound).sum())
        et_exceed_frac = et_exceed / max(len(et_df), 1)
        et_junc_stats[et] = {
            "n_events": int(len(et_df)),
            "max_junctions": int(et_n_juncs.max()),
            "median_junctions": float(et_n_juncs.median()),
            "q95_junctions": float(et_n_juncs.quantile(0.95)),
            "n_exceed_upper_bound": et_exceed,
            "exceed_fraction": round(et_exceed_frac, 4),
            "warning": f"Potential event junction over-expansion for event_type = {et}"
            if et_exceed_frac > 0.05 else "",
        }

    # Source/extraction stats
    source_dist = stats_df["event_junction_source"].value_counts().to_dict()
    extraction_dist = stats_df["event_junction_extraction_status"].value_counts().to_dict()

    drs_summary = {
        "coordinate_system": "0based_half_open",
        "gtf_coordinate_conversion": "exon_start_0based = GTF_start - 1; exon_end_0based = GTF_end",
        "n_total_junctions": int(len(drs_junctions)),
        "n_unique_events": int(drs_junctions["event_id"].nunique()),
        "n_gencode_annotated": int(drs_junctions["is_gencode_annotated_junction"].sum()),
        "n_drs_novel": int((~drs_junctions["is_gencode_annotated_junction"]).sum()),
        "n_events_by_event_junction_source": source_dist,
        "n_junctions_by_event_junction_source": drs_junctions["event_junction_source"].value_counts().to_dict(),
        "n_events_by_extraction_status": extraction_dist,
        "n_events_with_gt_10_junctions": events_gt_10,
        "n_events_with_gt_20_junctions": events_gt_20,
        "n_events_with_gt_50_junctions": events_gt_50,
        "median_junctions_per_event": float(juncs_per_event.median()),
        "q95_junctions_per_event": float(juncs_per_event.quantile(0.95)),
        "max_junctions_per_event": int(juncs_per_event.max()),
        "n_events_exceeding_expected_junction_upper_bound": n_exceed,
        "n_events_exceeding_expected_junction_upper_bound_by_event_type": et_junc_stats,
        "max_junctions_per_event_by_event_type": {et: s["max_junctions"] for et, s in et_junc_stats.items()},
        "median_junctions_per_event_by_event_type": {et: s["median_junctions"] for et, s in et_junc_stats.items()},
        "q95_junctions_per_event_by_event_type": {et: s["q95_junctions"] for et, s in et_junc_stats.items()},
    }
    with open(outdir / "drs_junction_table_summary.json", "w", encoding="utf-8") as fh:
        json.dump(drs_summary, fh, indent=2, ensure_ascii=False, default=str)

    log_time(f"DRS junction summary: {drs_summary['n_total_junctions']} junctions, "
             f"{drs_summary['n_gencode_annotated']} annotated, {drs_summary['n_drs_novel']} novel")
    log_time(f"Junction count distribution: median={drs_summary['median_junctions_per_event']:.1f}, "
             f"q95={drs_summary['q95_junctions_per_event']:.1f}, >10={events_gt_10}, >50={events_gt_50}")
    log_time("Batch 2 script 03 complete")
    return 0


if __name__ == "__main__":
    sys.exit(main())
