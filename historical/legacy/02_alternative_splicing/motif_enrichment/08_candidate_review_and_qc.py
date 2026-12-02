#!/usr/bin/env python
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
"""Publication-level QC for motif scanning pipeline.

Addresses QC items 4-10 from prompt_qc.txt:
  QC4:  RESCUE-ESE exact k-mer matching (FIMO p<1e-4 cannot detect exact 6-mers)
  QC5:  Universe1 exon-boundary-aware intronic windows
  QC6:  A3SS/A5SS splice-side verification
  QC7:  Universe2 exclude_event_regions policy
  QC8:  Universe3 per-transcript intron construction
  QC9:  TPM-only event check
  QC10: Denominator file generation

Usage:
  micromamba run -p env python historical/legacy/02_alternative_splicing/motif_enrichment/08_candidate_review_and_qc.py \
    --event-table data/candidate_events_final.tsv \
    --all-events data/all_events_qc.tsv \
    --gtf data/isoforms.gtf \
    --genome-fasta reference/GRCm39.primary_assembly.genome.fa \
    --motif-dir data/motif_analysis/01_motifs/processed \
    --output-dir data/motif_analysis/04_reports/qc \
    --fimo-dir data/motif_analysis/03_fimo \
    --metadata data/motif_analysis/02_sequences/metadata/sequence_metadata.tsv \
    --dry-run-n 5
"""

from __future__ import annotations

import argparse
import os
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from tqdm import tqdm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils_gtf_fasta import (
    parse_event_id, get_se_windows, get_a3ss_windows, get_a5ss_windows, get_ri_windows,
    parse_gtf_exons, build_gene_exon_index, extract_sequence,
    gc_content, n_content, reverse_complement, chrom_sizes_from_fasta,
    to_0based_halfopen, to_1based_closed, clamp_window,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("qc_publication")

SUPPORTED_EVENT_SET = {"SE", "A3", "A5", "RI"}


# ===========================================================================
# QC4: RESCUE-ESE exact k-mer matching
# ===========================================================================

def rescuese_exact_kmer_scan(
    sequences: pd.DataFrame,
    hexamers: list[str],
    output_dir: Path,
    batch_id: str,
) -> pd.DataFrame:
    """Scan sequences for exact RESCUE-ESE hexamer matches (k-mer matching).

    FIMO at p<1e-4 cannot reliably detect exact 6-mer matches because the
    p-value for a perfect match against a PWM with pseudocount 0.01 is ~0.0003,
    above the 1e-4 threshold.

    This function uses exact k-mer matching as a replacement.
    """
    logger.info("QC4: Running RESCUE-ESE exact hexamer scan on %d sequences", len(sequences))
    hexamer_set = set(h.upper() for h in hexamers)
    hits = []

    for _, row in tqdm(sequences.iterrows(), total=len(sequences), desc="RESCUE-ESE k-mer"):
        seq = str(row.get("sequence", ""))
        seq_id = str(row.get("sequence_id", ""))
        if not seq:
            continue
        seq_upper = seq.upper()
        for i in range(len(seq_upper) - 5):
            kmer = seq_upper[i:i+6]
            if kmer in hexamer_set:
                hits.append({
                    "database_name": "RESCUE-ESE",
                    "database_module": "exact_kmer",
                    "batch_id": batch_id,
                    "motif_id": f"RESCUE_ESE_KMER_{kmer}",
                    "motif_alt_id": kmer,
                    "sequence_id": seq_id,
                    "start": i + 1,
                    "stop": i + 6,
                    "strand": "+",
                    "score": 0.0,
                    "p_value": 0.0,       # exact match, no statistical test
                    "q_value_if_available": None,
                    "matched_sequence": kmer,
                })

    result = pd.DataFrame(hits)
    logger.info("QC4: RESCUE-ESE k-mer scan: %d hits across %d sequences",
                 len(result), result["sequence_id"].nunique() if len(result) > 0 else 0)
    return result


# ===========================================================================
# QC5: Exon-boundary-aware intronic windows
# ===========================================================================

def check_intronic_windows_against_exons(
    metadata_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_sizes: dict,
    output_dir: Path,
    n_examples: int = 20,
) -> pd.DataFrame:
    """QC5: Check that intronic windows do not overlap exons.

    For each intronic region, checks against GTF exons of the same gene.
    Outputs overlap flags and trims windows that cross exon boundaries.
    """
    logger.info("QC5: Checking intronic windows against exon boundaries...")

    gene_exon_index = build_gene_exon_index(gtf_exons)

    intronic = metadata_df[metadata_df["region_class"] == "intronic"].copy()
    if len(intronic) == 0:
        logger.warning("No intronic regions to check")
        return intronic

    overlap_records = []
    review_examples = []

    for _, row in tqdm(intronic.iterrows(), total=len(intronic), desc="QC5 intron check"):
        seq_id = row["sequence_id"]
        gene_id = row["gene_id"]
        chrom = row["chrom"]
        win_start = int(row["start_0based"])
        win_end = int(row["end_0based"])
        strand = row["strand"]

        # Get exons for this gene
        gene_exons = gene_exon_index.get(gene_id, [])

        # Find overlapping exons (same chrom, same strand)
        overlapping_exons = []
        for ex_chrom, ex_start, ex_end, ex_strand, ex_tx in gene_exons:
            if ex_chrom == chrom and ex_strand == strand:
                if win_start < ex_end and win_end > ex_start:
                    overlapping_exons.append((ex_start, ex_end, ex_tx))

        overlaps = len(overlapping_exons) > 0
        trimmed_start = win_start
        trimmed_end = win_end
        trimmed = False

        if overlaps:
            # Trim window to remove exon overlap
            for ex_start, ex_end, _ in sorted(overlapping_exons):
                if ex_start < trimmed_end and ex_end > trimmed_start:
                    if trimmed_start < ex_end <= trimmed_end:
                        trimmed_start = ex_end
                        trimmed = True
                    if trimmed_start <= ex_start < trimmed_end:
                        trimmed_end = ex_start
                        trimmed = True

        intronic_valid = (trimmed_end - trimmed_start) >= 10  # at least 10 nt remain

        overlap_records.append({
            "sequence_id": seq_id,
            "gene_id": gene_id,
            "chrom": chrom,
            "window_start_0b": win_start,
            "window_end_0b": win_end,
            "overlaps_exon_before_trim": overlaps,
            "trimmed_start_0b": trimmed_start,
            "trimmed_end_0b": trimmed_end,
            "trimmed_by_exon_boundary": trimmed,
            "intronic_window_valid": intronic_valid,
            "n_overlapping_exons": len(overlapping_exons),
        })

        # Collect examples for manual review
        if overlaps and len(review_examples) < n_examples * 4:
            review_examples.append({
                "sequence_id": seq_id,
                "gene_id": gene_id,
                "event_type": row.get("event_type", ""),
                "region_type": row.get("region_type", ""),
                "strand": strand,
                "window_0b": f"{win_start}-{win_end}",
                "overlapping_exons_0b": ";".join(f"{s}-{e}" for s, e, _ in overlapping_exons),
                "trimmed_window_0b": f"{trimmed_start}-{trimmed_end}",
                "intronic_valid": intronic_valid,
            })

    result_df = pd.DataFrame(overlap_records)

    # Write review examples
    review_df = pd.DataFrame(review_examples)
    review_path = output_dir / "QC5_intronic_exon_overlap_examples.tsv"
    review_df.to_csv(review_path, sep="\t", index=False)
    logger.info("QC5: %d/%d intronic windows overlap exon (%.1f%%)",
                 result_df["overlaps_exon_before_trim"].sum(), len(result_df),
                 100 * result_df["overlaps_exon_before_trim"].mean())
    logger.info("QC5: %d review examples -> %s", len(review_df), review_path)

    return result_df


# ===========================================================================
# QC6: A3SS/A5SS splice-side verification
# ===========================================================================

def check_splice_side(
    metadata_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
) -> pd.DataFrame:
    """QC6: Verify A3SS/A5SS windows are on correct splice side.

    - variable_exonic_segment should OVERLAP an exon
    - proximal_intronic_250 should NOT overlap an exon
    """
    logger.info("QC6: Checking A3SS/A5SS splice-side correctness...")

    gene_exon_index = build_gene_exon_index(gtf_exons)

    a3_a5 = metadata_df[
        metadata_df["event_type"].isin(["A3", "A5"])
    ].copy()

    check_rows = []
    n_var_exon_ok = 0
    n_var_exon_total = 0
    n_prox_intron_ok = 0
    n_prox_intron_total = 0

    for _, row in tqdm(a3_a5.iterrows(), total=len(a3_a5), desc="QC6 splice check"):
        region_type = row["region_type"]
        gene_id = row["gene_id"]
        chrom = row["chrom"]
        win_start = int(row["start_0based"])
        win_end = int(row["end_0based"])
        strand = row["strand"]
        region_class = row["region_class"]

        # Get exons for this gene
        gene_exons = gene_exon_index.get(gene_id, [])

        # Check overlap with exons
        overlapping = False
        for ex_chrom, ex_start, ex_end, ex_strand, _ in gene_exons:
            if ex_chrom == chrom and ex_strand == strand:
                if win_start < ex_end and win_end > ex_start:
                    overlapping = True
                    break

        is_var_exonic = "variable_exonic" in region_type
        is_prox_intronic = "proximal_intronic" in region_type or "intronic" in region_type

        if is_var_exonic:
            n_var_exon_total += 1
            if overlapping:
                n_var_exon_ok += 1
        elif is_prox_intronic:
            n_prox_intron_total += 1
            if not overlapping:
                n_prox_intron_ok += 1

        check_rows.append({
            "sequence_id": row["sequence_id"],
            "event_type": row["event_type"],
            "region_type": region_type,
            "region_class": region_class,
            "strand": strand,
            "gene_id": gene_id,
            "overlaps_exon_in_gtf": overlapping,
            "expected_overlap": is_var_exonic,
            "status": "OK" if (is_var_exonic and overlapping) or (is_prox_intronic and not overlapping) else "CHECK",
        })

    check_df = pd.DataFrame(check_rows)

    # Write examples
    examples_path = output_dir / "QC6_A3_A5_splice_side_examples.tsv"
    check_df.to_csv(examples_path, sep="\t", index=False)

    if n_var_exon_total > 0:
        logger.info("QC6: variable exonic segments overlap exon: %d/%d (%.1f%%)",
                     n_var_exon_ok, n_var_exon_total, 100 * n_var_exon_ok / n_var_exon_total)
    if n_prox_intron_total > 0:
        logger.info("QC6: proximal intronic regions do NOT overlap exon: %d/%d (%.1f%%)",
                     n_prox_intron_ok, n_prox_intron_total,
                     100 * n_prox_intron_ok / n_prox_intron_total if n_prox_intron_total > 0 else 0)
    logger.info("QC6: -> %s", examples_path)

    return check_df


# ===========================================================================
# QC7: Universe2 exclude_event_regions policy
# ===========================================================================

def rebuild_universe2_exclude_regions(
    event_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
    dry_run_n: Optional[int] = None,
) -> pd.DataFrame:
    """QC7: Rebuild Universe2 with exclude_event_regions policy.

    Instead of excluding entire genes with AS events, only exclude exons that
    overlap with detected AS event regions.
    """
    logger.info("QC7: Rebuilding Universe2 with exclude_event_regions policy...")

    # Collect AS event genomic regions
    event_regions = set()
    for _, row in event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)].iterrows():
        try:
            parsed = parse_event_id(str(row["event_id"]))
        except ValueError:
            continue
        chrom = parsed["chrom"]
        strand = parsed["strand"]
        # Collect all coordinates from the event
        for coord_item in parsed["coords"]:
            if isinstance(coord_item, tuple):
                s, e = coord_item
                event_regions.add((chrom, s - 1, e, strand))  # 0-based
            elif isinstance(coord_item, int):
                event_regions.add((chrom, coord_item - 1, coord_item + 1, strand))

    # Build per-gene exon list from GTF
    gene_exon_index = build_gene_exon_index(gtf_exons)

    # Count all transcripts per gene
    gene_tx_counts = defaultdict(set)
    for _, row in gtf_exons.iterrows():
        gene_tx_counts[row["gene_id"]].add(row["transcript_id"])

    constitutive_rows = []
    gene_stats = defaultdict(lambda: {"total_exons": 0, "excluded_by_overlap": 0, "kept": 0, "has_as_event": False})

    for gene_id, exon_list in gene_exon_index.items():
        # Determine if gene has AS events
        has_as = gene_id in set(
            parse_event_id(str(r["event_id"]))["gene_id"]
            for _, r in event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)].iterrows()
            if isinstance(r["event_id"], str)
        )

        # Count exon presence across all transcripts
        exon_tx_count = defaultdict(set)
        for chrom, start_0b, end_0b, strand, tx_id in exon_list:
            key = (chrom, start_0b, end_0b, strand)
            exon_tx_count[key].add(tx_id)

        all_tx = set()
        for _, _, _, _, tx_id in exon_list:
            all_tx.add(tx_id)
        n_total_tx = len(all_tx)
        if n_total_tx == 0:
            continue

        gene_stats[gene_id]["total_exons"] = len(exon_tx_count)
        gene_stats[gene_id]["has_as_event"] = has_as

        count = 0
        for (chrom, start_0b, end_0b, strand), txs in exon_tx_count.items():
            exon_len = end_0b - start_0b
            if exon_len < 30:
                continue
            if len(txs) != n_total_tx:
                continue

            # Check if this exon overlaps any AS event region
            overlaps_event = False
            for ev_chrom, ev_start, ev_end, ev_strand in event_regions:
                if (chrom == ev_chrom and strand == ev_strand and
                    start_0b < ev_end and end_0b > ev_start):
                    overlaps_event = True
                    break

            if overlaps_event:
                gene_stats[gene_id]["excluded_by_overlap"] += 1
                continue

            # Extract sequence
            chrom_len = genome_sizes.get(chrom, 0)
            cs, ce, alen, trunc = clamp_window(start_0b, end_0b, chrom_len)
            if alen < 30:
                continue

            seq = extract_sequence(genome_fasta, chrom, cs, ce, strand)
            if not seq:
                continue

            count += 1
            s1b = to_1based_closed(cs, ce)
            constitutive_rows.append({
                "sequence_id": f"U2_v2|CE|{len(constitutive_rows)+1:06d}|constitutive_exon_body|{gene_id}|{chrom}:{s1b[0]}-{s1b[1]}:{strand}",
                "source_universe": "Universe2",
                "event_id": "",
                "event_type": "constitutive_exon",
                "gene_id": gene_id,
                "gene_name": "",
                "transcript_id_if_available": "",
                "chrom": chrom,
                "start_0based": cs,
                "end_0based": ce,
                "start_1based": s1b[0],
                "end_1based": s1b[1],
                "strand": strand,
                "region_type": "constitutive_exon_body",
                "region_class": "exonic",
                "region_length": alen,
                "actual_length": alen,
                "expected_length": end_0b - start_0b,
                "truncated_window": trunc,
                "gc_content": round(gc_content(seq), 6),
                "n_content": round(n_content(seq), 6),
                "event_tpm_if_available": "",
                "host_gene_tpm_if_available": "",
                "source_table": "gtf_constitutive_exons_v2_exclude_regions",
                "notes": "Exon in all transcripts; >=30bp; excludes AS event overlap regions only",
                "sequence": seq,
            })
            gene_stats[gene_id]["kept"] += 1

            if dry_run_n and count >= dry_run_n:
                break

    result_df = pd.DataFrame(constitutive_rows)
    logger.info("QC7: Universe2 v2: %d constitutive exons from %d genes",
                 len(result_df), len(gene_stats))

    # Write stats
    stats_rows = []
    for gene_id, stats in gene_stats.items():
        stats_rows.append({
            "gene_id": gene_id,
            "has_as_event": stats["has_as_event"],
            "total_constitutive_exons": stats["total_exons"],
            "excluded_by_as_overlap": stats["excluded_by_overlap"],
            "kept_constitutive_exons": stats["kept"],
        })
    stats_df = pd.DataFrame(stats_rows)
    stats_path = output_dir / "QC7_universe2_gene_stats.tsv"
    stats_df.to_csv(stats_path, sep="\t", index=False)

    # Summary
    genes_with_as = stats_df[stats_df["has_as_event"]].shape[0] if len(stats_df) > 0 else 0
    logger.info("QC7: Genes with AS events contributing U2 exons: %d", genes_with_as)
    logger.info("QC7: -> %s", stats_path)

    return result_df


# ===========================================================================
# QC8: Universe3 per-transcript intron construction
# ===========================================================================

def rebuild_universe3_per_transcript(
    event_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
    dry_run_n: Optional[int] = None,
) -> pd.DataFrame:
    """QC8: Build non-retained introns per transcript, not per gene.

    Groups exons by transcript_id, finds introns between adjacent exons
    within each transcript. Counts supporting transcripts.
    Excludes introns that overlap detected RI events.
    """
    logger.info("QC8: Rebuilding Universe3 with per-transcript intron construction...")

    # Collect RI event intron regions
    ri_introns = set()
    for _, row in event_df[event_df["event_type"] == "RI"].iterrows():
        try:
            p = parse_event_id(str(row["event_id"]))
            coords = p["coords"]
            if len(coords) >= 2 and isinstance(coords[1], tuple):
                c2, d1 = coords[1]
                ri_introns.add((p["chrom"], c2 - 1, d1, p["strand"]))
        except (ValueError, IndexError):
            pass

    # Group exons by transcript_id
    tx_exons = defaultdict(list)
    for _, row in gtf_exons.iterrows():
        tx_exons[row["transcript_id"]].append({
            "chrom": row["chrom"],
            "start_0b": row["start_0b"],
            "end_0b": row["end_0b"],
            "strand": row["strand"],
            "gene_id": row["gene_id"],
        })

    # Find introns within each transcript
    intron_rows = []
    for tx_id, exons in tqdm(tx_exons.items(), desc="QC8 per-tx introns"):
        if len(exons) < 2:
            continue

        # Sort exons by genomic position
        exons.sort(key=lambda x: x["start_0b"])

        for i in range(len(exons) - 1):
            ex_a = exons[i]
            ex_b = exons[i + 1]

            # Must be same chrom and strand
            if ex_a["chrom"] != ex_b["chrom"] or ex_a["strand"] != ex_b["strand"]:
                continue

            intron_start = ex_a["end_0b"]
            intron_end = ex_b["start_0b"]
            intron_len = intron_end - intron_start

            if intron_len < 50:
                continue

            # Check against RI events
            intron_key = (ex_a["chrom"], intron_start, intron_end, ex_a["strand"])
            if intron_key in ri_introns:
                continue

            # Merge with existing or add new
            found = False
            for existing in intron_rows:
                if (existing["chrom"] == ex_a["chrom"] and
                    existing["start_0b"] == intron_start and
                    existing["end_0b"] == intron_end and
                    existing["strand"] == ex_a["strand"]):
                    existing["supporting_transcripts"] += 1
                    found = True
                    break

            if not found:
                intron_rows.append({
                    "gene_id": ex_a["gene_id"],
                    "chrom": ex_a["chrom"],
                    "start_0b": intron_start,
                    "end_0b": intron_end,
                    "strand": ex_a["strand"],
                    "intron_length": intron_len,
                    "supporting_transcripts": 1,
                    "sample_transcript_id": tx_id,
                })

    intron_df = pd.DataFrame(intron_rows)
    if len(intron_df) == 0:
        return pd.DataFrame()

    # Deduplicate: same intron from different transcripts → max supporting
    intron_df = intron_df.groupby(
        ["chrom", "start_0b", "end_0b", "strand"]
    ).agg({
        "gene_id": "first",
        "intron_length": "first",
        "supporting_transcripts": "sum",
        "sample_transcript_id": "first",
    }).reset_index()

    if dry_run_n and len(intron_df) > dry_run_n * 4:
        intron_df = intron_df.sample(n=dry_run_n * 4, random_state=42)

    logger.info("QC8: %d unique non-retained introns", len(intron_df))

    # Extract sequences
    seq_rows = []
    for _, intr in tqdm(intron_df.iterrows(), total=len(intron_df), desc="QC8 extract"):
        chrom = intr["chrom"]
        strand = intr["strand"]
        start_0b = int(intr["start_0b"])
        end_0b = int(intr["end_0b"])
        chrom_len = genome_sizes.get(chrom, 0)

        # 5' and 3' ends — strand-aware
        if strand == "+":
            fiveprime_start = start_0b
            fiveprime_end = min(start_0b + 250, end_0b)
            threeprime_start = max(start_0b, end_0b - 250)
            threeprime_end = end_0b
        else:
            fiveprime_start = max(start_0b, end_0b - 250)
            fiveprime_end = end_0b
            threeprime_start = start_0b
            threeprime_end = min(start_0b + 250, end_0b)

        for rtype, (rs, re) in [
            ("non_retained_intron_5prime_end_250", (fiveprime_start, fiveprime_end)),
            ("non_retained_intron_3prime_end_250", (threeprime_start, threeprime_end)),
        ]:
            cs, ce, alen, trunc = clamp_window(rs, re, chrom_len)
            if alen < 10:
                continue
            seq = extract_sequence(genome_fasta, chrom, cs, ce, strand)
            if not seq:
                continue
            s1b = to_1based_closed(cs, ce)
            seq_id = (
                f"U3_v2|NRI|{len(seq_rows)+1:06d}|{rtype}|"
                f"{intr['gene_id']}|{chrom}:{s1b[0]}-{s1b[1]}:{strand}"
            )
            seq_rows.append({
                "sequence_id": seq_id,
                "source_universe": "Universe3",
                "event_id": "",
                "event_type": "non_retained_intron",
                "gene_id": intr["gene_id"],
                "gene_name": "",
                "transcript_id_if_available": str(intr.get("sample_transcript_id", "")),
                "chrom": chrom,
                "start_0based": cs,
                "end_0based": ce,
                "start_1based": s1b[0],
                "end_1based": s1b[1],
                "strand": strand,
                "region_type": rtype,
                "region_class": "intronic",
                "region_length": alen,
                "actual_length": alen,
                "expected_length": re - rs,
                "truncated_window": trunc,
                "gc_content": round(gc_content(seq), 6),
                "n_content": round(n_content(seq), 6),
                "event_tpm_if_available": "",
                "host_gene_tpm_if_available": "",
                "source_table": "gtf_per_transcript_introns",
                "notes": f"Per-transcript intron; {intr['supporting_transcripts']} supporting transcripts; length={intr['intron_length']}bp",
                "sequence": seq,
            })

    result_df = pd.DataFrame(seq_rows)
    logger.info("QC8: Universe3 v2: %d sequences from %d unique introns",
                 len(result_df), intron_df["supporting_transcripts"].nunique() if len(intron_df) > 0 else 0)

    # Write intron stats
    intron_path = output_dir / "QC8_non_retained_intron_stats.tsv"
    intron_df.to_csv(intron_path, sep="\t", index=False)

    return result_df


# ===========================================================================
# QC9: TPM-only event check
# ===========================================================================

def check_tpm_only_events(
    candidate_events: pd.DataFrame,
    all_events: pd.DataFrame,
    output_dir: Path,
) -> pd.DataFrame:
    """QC9: Compare TPM>1 events with candidate_events_final (PSI-filtered).

    If many events have TPM>1 but invalid PSI, generate candidate_events_tpm_only.tsv.
    """
    logger.info("QC9: Checking TPM-only vs PSI-filtered events...")

    can_ids = set(candidate_events["event_id"])

    # In all_events, check which pass TPM threshold
    tpm_col = None
    for col in ["max_event_TPM", "mean_event_TPM"]:
        if col in all_events.columns:
            tpm_col = col
            break

    if tpm_col is None:
        logger.warning("QC9: No TPM column found in all_events")
        return pd.DataFrame()

    # Events with TPM > 1
    tpm_gt_1 = all_events[all_events[tpm_col] > 1]
    tpm_ids = set(tpm_gt_1["event_id"])

    # Events in TPM>1 but NOT in candidate_events_final
    tpm_only_ids = tpm_ids - can_ids
    tpm_only = all_events[all_events["event_id"].isin(tpm_only_ids)]

    logger.info("QC9: All events with TPM>1: %d", len(tpm_ids))
    logger.info("QC9: In candidate_events_final: %d", len(tpm_ids & can_ids))
    logger.info("QC9: TPM>1 but NOT in candidate (PSI invalid): %d (%.1f%%)",
                 len(tpm_only_ids), 100 * len(tpm_only_ids) / len(tpm_ids) if tpm_ids else 0)

    if len(tpm_only) > 0:
        tpm_only_path = output_dir / "candidate_events_tpm_only.tsv"
        tpm_only.to_csv(tpm_only_path, sep="\t", index=False)
        logger.info("QC9: TPM-only events -> %s", tpm_only_path)

    return tpm_only


# ===========================================================================
# QC10: Denominator file
# ===========================================================================

def generate_denominator(
    metadata_df: pd.DataFrame,
    motif_manifest: pd.DataFrame,
    output_dir: Path,
) -> pd.DataFrame:
    """QC10: Generate denominator file for enrichment analysis.

    For each database × motif × universe × region_type combination,
    record the number of eligible sequences (denominator for enrichment).
    """
    logger.info("QC10: Generating denominator file...")

    if len(metadata_df) == 0 or motif_manifest is None or len(motif_manifest) == 0:
        logger.warning("QC10: Missing data for denominator")
        return pd.DataFrame()

    # Map database names
    DB_MAP = {
        "RESCUE-ESE": "rescue_ese",
        "CISBP-RNA": "cisbp",
        "ATtRACT": "attract",
    }

    rows = []
    for _, db_row in motif_manifest.iterrows():
        db_name = db_row["database_name"]
        motif_count = db_row["motif_count_filtered"]

        # Determine eligible sequences based on database rules
        if db_name == "RESCUE-ESE":
            # Only exonic regions
            eligible = metadata_df[metadata_df["region_class"] == "exonic"]
        else:
            eligible = metadata_df

        for univ in sorted(eligible["source_universe"].unique()):
            univ_df = eligible[eligible["source_universe"] == univ]
            n_eligible = univ_df["sequence_id"].nunique()

            for rtype in sorted(univ_df["region_type"].unique()):
                rtype_df = univ_df[univ_df["region_type"] == rtype]
                n_seq = rtype_df["sequence_id"].nunique()

                rows.append({
                    "database_name": db_name,
                    "database_module": DB_MAP.get(db_name, db_name),
                    "motif_count": motif_count,
                    "source_universe": univ,
                    "region_type": rtype,
                    "n_eligible_sequences": n_seq,
                    "region_class": rtype_df["region_class"].iloc[0] if len(rtype_df) > 0 else "",
                })

    denom_df = pd.DataFrame(rows)
    denom_path = output_dir / "sequence_motif_denominator.tsv"
    denom_df.to_csv(denom_path, sep="\t", index=False)
    logger.info("QC10: Denominator file -> %s (%d rows)", denom_path, len(denom_df))

    return denom_df


# ===========================================================================
# Main
# ===========================================================================

def main():
    parser = argparse.ArgumentParser(description="Publication-level QC for motif scanning pipeline")
    parser.add_argument("--event-table", required=True, type=Path,
                        help="candidate_events_final.tsv (PSI-filtered)")
    parser.add_argument("--all-events", required=True, type=Path,
                        help="all_events_qc.tsv (all events before PSI filter)")
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--genome-fasta", required=True, type=Path)
    parser.add_argument("--motif-dir", required=True, type=Path,
                        help="Directory with processed MEME files")
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--metadata", type=Path, default=None,
                        help="Existing sequence metadata (for QC5-6)")
    parser.add_argument("--fimo-dir", type=Path, default=None)
    parser.add_argument("--dry-run-n", type=int, default=None)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)

    logger.info("=" * 70)
    logger.info("PUBLICATION QC — Motif Scanning Pipeline")
    logger.info("=" * 70)

    # Load data
    event_df = pd.read_csv(args.event_table, sep="\t", low_memory=False)
    all_events_df = pd.read_csv(args.all_events, sep="\t", low_memory=False)
    gtf_exons = parse_gtf_exons(args.gtf)
    genome_fasta = Fasta(str(args.genome_fasta))
    genome_sizes = chrom_sizes_from_fasta(args.genome_fasta)
    motif_manifest = pd.read_csv(args.motif_dir.parent / "motif_database_manifest.tsv", sep="\t")

    logger.info("Data loaded: %d candidate events, %d all events, %d GTF exons",
                 len(event_df), len(all_events_df), len(gtf_exons))

    # Load existing metadata if available
    metadata_df = None
    if args.metadata and args.metadata.exists():
        metadata_df = pd.read_csv(args.metadata, sep="\t", low_memory=False)
        logger.info("Existing metadata: %d sequences", len(metadata_df))

    # --- QC4: RESCUE-ESE exact k-mer test ---
    logger.info("\n" + "=" * 70)
    logger.info("QC4: RESCUE-ESE exact k-mer matching")
    logger.info("=" * 70)

    # Load RESCUE-ESE hexamers
    rescue_tsv = args.motif_dir / "rescue_ese_hexamers.tsv"
    if rescue_tsv.exists():
        rescue_df = pd.read_csv(rescue_tsv, sep="\t")
        hexamers = rescue_df["motif_sequence"].tolist()
        logger.info("QC4: Loaded %d RESCUE-ESE hexamers", len(hexamers))

        # Test: scan a small test sequence
        if metadata_df is not None and len(metadata_df) > 0:
            exonic = metadata_df[metadata_df["region_class"] == "exonic"].head(100)
            if len(exonic) > 0:
                kmer_hits = rescuese_exact_kmer_scan(
                    exonic, hexamers, args.output_dir, "rescue_ese__QC4_test"
                )
                if len(kmer_hits) > 0:
                    kmer_path = args.output_dir / "QC4_rescuese_kmer_test_hits.tsv"
                    kmer_hits.to_csv(kmer_path, sep="\t", index=False)
                    logger.info("QC4: %d k-mer hits in %d sequences -> %s",
                                 len(kmer_hits), exonic["sequence_id"].nunique(), kmer_path)
                else:
                    logger.info("QC4: 0 k-mer hits in %d sequences (may need larger sample)",
                                 len(exonic))

    # --- QC5: Intronic window exon boundary check ---
    logger.info("\n" + "=" * 70)
    logger.info("QC5: Exon-boundary-aware intronic windows")
    logger.info("=" * 70)
    if metadata_df is not None and len(metadata_df) > 0:
        qc5_df = check_intronic_windows_against_exons(
            metadata_df, gtf_exons, genome_sizes, args.output_dir
        )

    # --- QC6: A3SS/A5SS splice-side verification ---
    logger.info("\n" + "=" * 70)
    logger.info("QC6: A3SS/A5SS splice-side check")
    logger.info("=" * 70)
    if metadata_df is not None and len(metadata_df) > 0:
        qc6_df = check_splice_side(
            metadata_df, gtf_exons, genome_fasta, genome_sizes, args.output_dir
        )

    # --- QC7: Universe2 rebuild ---
    logger.info("\n" + "=" * 70)
    logger.info("QC7: Universe2 exclude_event_regions policy")
    logger.info("=" * 70)
    u2_v2 = rebuild_universe2_exclude_regions(
        event_df, gtf_exons, genome_fasta, genome_sizes, args.output_dir,
        dry_run_n=args.dry_run_n
    )

    # --- QC8: Universe3 per-transcript ---
    logger.info("\n" + "=" * 70)
    logger.info("QC8: Universe3 per-transcript intron construction")
    logger.info("=" * 70)
    u3_v2 = rebuild_universe3_per_transcript(
        event_df, gtf_exons, genome_fasta, genome_sizes, args.output_dir,
        dry_run_n=args.dry_run_n
    )

    # --- QC9: TPM-only events ---
    logger.info("\n" + "=" * 70)
    logger.info("QC9: TPM-only event check")
    logger.info("=" * 70)
    tpm_only = check_tpm_only_events(event_df, all_events_df, args.output_dir)

    # --- QC10: Denominator ---
    logger.info("\n" + "=" * 70)
    logger.info("QC10: Denominator file")
    logger.info("=" * 70)
    # Use all available metadata
    all_meta_parts = []
    if metadata_df is not None:
        all_meta_parts.append(metadata_df)
    if len(u2_v2) > 0:
        all_meta_parts.append(u2_v2)
    if len(u3_v2) > 0:
        all_meta_parts.append(u3_v2)

    combined_meta = pd.concat(all_meta_parts, ignore_index=True) if all_meta_parts else pd.DataFrame()
    denom_df = generate_denominator(combined_meta, motif_manifest, args.output_dir)

    logger.info("\n" + "=" * 70)
    logger.info("QC COMPLETE")
    logger.info("Output: %s", args.output_dir)


if __name__ == "__main__":
    main()
