#!/usr/bin/env python
"""Historical pre-correction window extractor.

This file is retained for provenance and is not the default R2 M5 route.
The release route starts from the signed M1B2B/M1B2C/M3D stage outputs and
the 4,144-key assembly in ``m5/compute_s3.py``.

Extract motif scanning windows from AS events, constitutive exons, and non-retained introns.

Generates FASTA files and sequence metadata.

Usage:
  python historical/legacy/02_alternative_splicing/motif_enrichment/02_extract_scan_windows.py \
    --event-table data/candidate_events_final.tsv \
    --gtf data/isoforms.gtf \
    --genome-fasta reference/GRCm39.primary_assembly.genome.fa \
    --output-dir data/motif_analysis/02_sequences \
    --dry-run-n 5
"""

from __future__ import annotations

import argparse
import os
import csv
import logging
import sys
from collections import defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from pyfaidx import Fasta
from tqdm import tqdm

from utils_gtf_fasta import (
    NO_VALID_WINDOW,
    clamp_window,
    parse_event_id,
    get_se_windows,
    get_a3ss_windows,
    get_a5ss_windows,
    get_ri_windows,
    get_gtf_aware_intronic_windows,
    parse_gtf_exons,
    build_gene_exon_index,
    find_constitutive_exons,
    find_non_retained_introns,
    extract_sequence,
    gc_content,
    n_content,
    chrom_sizes_from_fasta,
    to_0based_halfopen,
    to_1based_closed,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("extract_windows")

SUPPORTED_EVENT_SET = {"SE", "A3", "A5", "RI"}


def detect_sep(path: Path) -> str:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        sample = fh.read(4096)
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters="\t,")
        return dialect.delimiter
    except csv.Error:
        return "\t"


def extract_event_windows(
    event_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
    dry_run_n: Optional[int] = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Extract scan windows for all supported events.

    Returns (sequence_metadata, failed_extractions).
    """
    metadata_rows = []
    failed_rows = []

    # Build gene exon index for finding adjacent exon boundaries
    gene_exon_index = build_gene_exon_index(gtf_exons)

    # Filter to supported event types
    supported = event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)].copy()

    if dry_run_n:
        # Take N events per type for dry run
        subsets = []
        for etype in SUPPORTED_EVENT_SET:
            subset = supported[supported["event_type"] == etype]
            if len(subset) > 0:
                subsets.append(subset.head(dry_run_n))
        supported = pd.concat(subsets, ignore_index=True)
        logger.info("DRY RUN: selected %d events", len(supported))

    logger.info("Processing %d supported events", len(supported))

    # Check for optional columns
    tpm_col = None
    for col in ["max_event_TPM", "mean_event_TPM", "median_event_TPM"]:
        if col in supported.columns:
            tpm_col = col
            break

    seq_counter = defaultdict(int)

    for _, row in tqdm(supported.iterrows(), total=len(supported), desc="Extracting event windows"):
        event_id = str(row["event_id"])
        gene_id = str(row["gene_id"])
        event_type = str(row["event_type"])

        try:
            parsed = parse_event_id(event_id)
        except ValueError as e:
            failed_rows.append({
                "event_id": event_id,
                "gene_id": gene_id,
                "event_type": event_type,
                "failure_reason": f"event_id_parse_error: {e}",
            })
            continue

        chrom = parsed["chrom"]
        strand = parsed["strand"]

        # Try multiple chromosome naming conventions
        chrom_variants = [chrom, chrom.replace("chr", ""), f"chr{chrom.replace('chr', '')}"]
        matched_chrom = None
        for cv in chrom_variants:
            if cv in genome_sizes:
                matched_chrom = cv
                break

        if matched_chrom is None:
            failed_rows.append({
                "event_id": event_id,
                "gene_id": gene_id,
                "event_type": event_type,
                "failure_reason": f"chromosome_not_in_genome: {chrom}",
            })
            continue

        chrom_length = genome_sizes[matched_chrom]
        event_tpm = row.get(tpm_col) if tpm_col else None

        try:
            if event_type == "RI":
                windows = get_ri_windows(parsed)
            elif event_type in ("SE", "A3", "A5"):
                # Use GTF-aware intronic windows for SE, A3, A5
                windows = get_gtf_aware_intronic_windows(
                    parsed, gene_exon_index, genome_sizes
                )
            else:
                continue
        except Exception as e:
            failed_rows.append({
                "event_id": event_id,
                "gene_id": gene_id,
                "event_type": event_type,
                "failure_reason": f"window_calculation_error: {e}",
            })
            continue

        # Process each window
        for region_type, coords in windows.items():
            if region_type in ("chrom", "strand", "event_type", "gene_id"):
                continue

            if not isinstance(coords, tuple) or len(coords) != 2:
                failed_rows.append({
                    "event_id": event_id,
                    "gene_id": gene_id,
                    "event_type": event_type,
                    "region_type": region_type,
                    "failure_reason": f"invalid_window_coords: {coords!r}",
                })
                continue

            w_start, w_end = coords

            # Check for NO_VALID_WINDOW sentinel before clamping
            if w_start == NO_VALID_WINDOW[0] and w_end == NO_VALID_WINDOW[1]:
                failed_rows.append({
                    "event_id": event_id,
                    "gene_id": gene_id,
                    "event_type": event_type,
                    "region_type": region_type,
                    "failure_reason": "no_adjacent_exon_found_in_gtf_or_no_valid_intronic_window",
                })
                continue

            # Clamp to chromosome boundaries
            clamped_start, clamped_end, actual_len, truncated = clamp_window(
                w_start, w_end, chrom_length
            )

            if actual_len <= 0:
                failed_rows.append({
                    "event_id": event_id,
                    "gene_id": gene_id,
                    "event_type": event_type,
                    "region_type": region_type,
                    "failure_reason": "zero_length_window",
                })
                continue

            # Determine region class (exonic or intronic)
            if "intron" in region_type or "intronic" in region_type:
                region_class = "intronic"
            elif "exon" in region_type or "exonic" in region_type:
                region_class = "exonic"
            else:
                region_class = "exonic"  # default for alt_exon_body etc.

            # Extract sequence
            seq = extract_sequence(genome_fasta, matched_chrom, clamped_start, clamped_end, strand)

            if not seq:
                failed_rows.append({
                    "event_id": event_id,
                    "gene_id": gene_id,
                    "event_type": event_type,
                    "region_type": region_type,
                    "failure_reason": "fasta_extraction_failed",
                })
                continue

            # Build unique sequence_id
            seq_counter[event_type] += 1
            seq_idx = seq_counter[event_type]
            s1b = to_1based_closed(clamped_start, clamped_end)
            seq_id = (
                f"U1|{event_type}|{seq_idx:06d}|{region_type}|"
                f"{gene_id}|{matched_chrom}:{s1b[0]}-{s1b[1]}:{strand}"
            )

            expected_len = w_end - w_start
            gc = gc_content(seq)
            nc = n_content(seq)

            metadata_rows.append({
                "sequence_id": seq_id,
                "source_universe": "Universe1",
                "event_id": event_id,
                "event_type": event_type,
                "gene_id": gene_id,
                "gene_name": "",
                "transcript_id_if_available": "",
                "chrom": matched_chrom,
                "start_0based": clamped_start,
                "end_0based": clamped_end,
                "start_1based": s1b[0],
                "end_1based": s1b[1],
                "strand": strand,
                "region_type": region_type,
                "region_class": region_class,
                "region_length": actual_len,
                "actual_length": actual_len,
                "expected_length": expected_len,
                "truncated_window": truncated,
                "gc_content": round(gc, 6),
                "n_content": round(nc, 6),
                "event_tpm_if_available": event_tpm,
                "host_gene_tpm_if_available": "",
                "source_table": "candidate_events_final",
                "notes": "",
                "sequence": seq,
            })

    metadata_df = pd.DataFrame(metadata_rows)
    failed_df = pd.DataFrame(failed_rows)
    return metadata_df, failed_df


def extract_constitutive_exons(
    event_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
    dry_run_n: Optional[int] = None,
    policy: str = "exclude_event_regions",
    min_tx_fraction: float = 1.0,
) -> pd.DataFrame:
    """Extract constitutive exon sequences (Universe2).

    policy='exclude_event_regions': Exclude only exons that overlap AS event regions
      (instead of excluding entire genes that have any AS event).
    policy='exclude_event_genes': Exclude all exons from genes with any AS event.
    min_tx_fraction: minimum fraction of transcripts an exon must appear in.
      Default 1.0 (strict constitutive). Use <1.0 for lenient mode.
    """
    logger.info("Extracting constitutive exons (Universe2, policy=%s)...", policy)

    # Build per-transcript exon presence
    from collections import defaultdict
    tx_exons_map = defaultdict(list)
    for _, row in gtf_exons.iterrows():
        tx_exons_map[row["transcript_id"]].append((
            row["chrom"], row["start_0b"], row["end_0b"], row["strand"],
            row["gene_id"]
        ))

    # Count total transcripts per gene
    gene_tx_counts = defaultdict(set)
    for _, row in gtf_exons.iterrows():
        gene_tx_counts[row["gene_id"]].add(row["transcript_id"])

    # Build event region index (chrom -> strand -> list of intervals) for exclude_event_regions
    event_regions_by_chrom = defaultdict(lambda: defaultdict(list))
    if policy == "exclude_event_regions":
        for _, row in event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)].iterrows():
            try:
                p = parse_event_id(str(row["event_id"]))
            except ValueError:
                continue
            for coord_item in p["coords"]:
                if isinstance(coord_item, tuple):
                    s, e = coord_item
                    event_regions_by_chrom[p["chrom"]][p["strand"]].append((s - 1, e))
                elif isinstance(coord_item, int):
                    event_regions_by_chrom[p["chrom"]][p["strand"]].append(
                        (coord_item - 1, coord_item + 101))
        # Sort intervals for efficient overlap check
        for chrom in event_regions_by_chrom:
            for strand in event_regions_by_chrom[chrom]:
                event_regions_by_chrom[chrom][strand].sort()

    # Count exon presence across transcripts per gene
    gene_exon_tx_counts = defaultdict(lambda: defaultdict(set))
    for _, row in gtf_exons.iterrows():
        key = (row["chrom"], row["start_0b"], row["end_0b"], row["strand"])
        gene_exon_tx_counts[row["gene_id"]][key].add(row["transcript_id"])

    rows = []
    seq_idx = 0
    failed = 0
    n_genes_processed = 0
    n_genes_total = len(gene_exon_tx_counts)

    # Process genes: prioritize host genes of AS events, then sample others
    event_gene_ids = set()
    for _, row in event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)].iterrows():
        try:
            p = parse_event_id(str(row["event_id"]))
            event_gene_ids.add(p["gene_id"])
        except ValueError:
            pass

    gene_ids_to_process = list(event_gene_ids)
    if dry_run_n:
        # Add a sample of non-event genes
        import random
        other_genes = [g for g in list(gene_exon_tx_counts.keys())[:5000] if g not in event_gene_ids]
        gene_ids_to_process.extend(other_genes[:dry_run_n * 5])
    else:
        gene_ids_to_process.extend(g for g in gene_exon_tx_counts if g not in event_gene_ids)

    for gene_id in tqdm(gene_ids_to_process, desc="U2 constitutive exons"):
        exon_tx_sets = gene_exon_tx_counts.get(gene_id, {})
        if not exon_tx_sets:
            continue

        total_tx = gene_tx_counts.get(gene_id, set())
        n_total_tx = len(total_tx)
        if n_total_tx == 0:
            continue

        n_genes_processed += 1
        count = 0
        for (chrom, start_0b, end_0b, strand), txs in exon_tx_sets.items():
            exon_len = end_0b - start_0b
            if exon_len < 30:
                continue
            # Must be present in sufficient fraction of transcripts
            tx_fraction = len(txs) / n_total_tx
            if tx_fraction < min_tx_fraction:
                continue
            # Check event region overlap
            if policy == "exclude_event_regions":
                overlaps = False
                for ev_s, ev_e in event_regions_by_chrom.get(chrom, {}).get(strand, []):
                    if start_0b < ev_e and end_0b > ev_s:
                        overlaps = True
                        break
                if overlaps:
                    continue

            # Extract sequence
            chrom_len = genome_sizes.get(chrom, 0)
            cs, ce, alen, trunc = clamp_window(start_0b, end_0b, chrom_len)
            if alen < 30:
                continue
            seq = extract_sequence(genome_fasta, chrom, cs, ce, strand)
            if not seq:
                failed += 1
                continue

            seq_idx += 1
            count += 1
            s1b = to_1based_closed(cs, ce)
            rows.append({
                "sequence_id": f"U2|CE|{seq_idx:06d}|constitutive_exon_body|{gene_id}|{chrom}:{s1b[0]}-{s1b[1]}:{strand}",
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
                "source_table": "gtf_constitutive_exons",
                "notes": (
                    f"Present in {len(txs)}/{n_total_tx} transcripts; "
                    f"tx_fraction={tx_fraction:.3f}; min_tx_fraction={min_tx_fraction}; "
                    f">=30bp; policy={policy}"
                    + ("; lenient constitutive-like exon mode" if min_tx_fraction < 1.0 else "")
                ),
                "sequence": seq,
            })
            if dry_run_n and count >= dry_run_n:
                break

    logger.info("U2: %d constitutive exons from %d genes (failed: %d)",
                 len(rows), n_genes_processed, failed)
    return pd.DataFrame(rows)


def extract_non_retained_introns(
    event_df: pd.DataFrame,
    gtf_exons: pd.DataFrame,
    genome_fasta: Fasta,
    genome_sizes: dict,
    output_dir: Path,
    dry_run_n: Optional[int] = None,
    policy: str = "per_transcript",
) -> pd.DataFrame:
    """Extract non-retained intron end sequences (Universe3).

    policy='per_transcript': Build introns from adjacent exons within each transcript.
      Deduplicate identical introns and count supporting transcripts.
    policy='per_gene': Build introns from adjacent exons sorted across all transcripts
      of a gene (old behavior, less accurate).
    """
    logger.info("Extracting non-retained introns (Universe3, policy=%s)...", policy)

    # Collect RI event intron regions for exclusion
    ri_introns = set()
    for eid in event_df[event_df["event_type"] == "RI"]["event_id"]:
        try:
            p = parse_event_id(eid)
            coords = p["coords"]
            if len(coords) >= 2 and isinstance(coords[1], tuple):
                c2, d1 = coords[1]
                ri_introns.add((p["chrom"], c2 - 1, d1, p["strand"]))
        except (ValueError, IndexError):
            pass

    from collections import defaultdict
    # Group exons by transcript_id
    tx_exons = defaultdict(list)
    for _, row in gtf_exons.iterrows():
        tx_exons[row["transcript_id"]].append({
            "chrom": row["chrom"], "start_0b": row["start_0b"],
            "end_0b": row["end_0b"], "strand": row["strand"],
            "gene_id": row["gene_id"],
        })

    # Process introns per transcript
    tx_items = list(tx_exons.items())
    if dry_run_n:
        import random
        random.seed(42)
        tx_items = random.sample(tx_items, min(dry_run_n * 100, len(tx_items)))

    intron_support = defaultdict(lambda: {"count": 0, "gene_id": "", "sample_tx": ""})
    for tx_id, exons in tqdm(tx_items, desc="U3 per-tx introns"):
        if len(exons) < 2:
            continue
        exons.sort(key=lambda x: x["start_0b"])
        for i in range(len(exons) - 1):
            a, b = exons[i], exons[i + 1]
            if a["chrom"] != b["chrom"] or a["strand"] != b["strand"]:
                continue
            intron_start = a["end_0b"]
            intron_end = b["start_0b"]
            if intron_end - intron_start < 50:
                continue
            intron_key = (a["chrom"], intron_start, intron_end, a["strand"])
            if intron_key in ri_introns:
                continue
            key = intron_key
            intron_support[key]["count"] += 1
            intron_support[key]["gene_id"] = a["gene_id"]
            intron_support[key]["sample_tx"] = tx_id

    logger.info("U3: %d unique non-retained introns from per-transcript construction",
                 len(intron_support))

    # Sample if dry run
    items = list(intron_support.items())
    if dry_run_n and len(items) > dry_run_n * 4:
        import random
        random.seed(42)
        items = random.sample(items, dry_run_n * 4)

    rows = []
    qc_examples = []
    seq_idx = 0
    for (chrom, start_0b, end_0b, strand), info in tqdm(items, desc="U3 extract"):
        gene_id = info["gene_id"]
        sup_count = info["count"]
        chrom_len = genome_sizes.get(chrom, 0)

        if strand == "+":
            # + strand: 5' = low-coordinate (left), 3' = high-coordinate (right)
            fiveprime_start = start_0b
            fiveprime_end = min(start_0b + 250, end_0b)
            threeprime_start = max(start_0b, end_0b - 250)
            threeprime_end = end_0b
        else:
            # - strand: 5' = high-coordinate (right), 3' = low-coordinate (left)
            fiveprime_start = max(start_0b, end_0b - 250)
            fiveprime_end = end_0b
            threeprime_start = start_0b
            threeprime_end = min(start_0b + 250, end_0b)

        for rtype, (rs, re), expected_ori in [
            ("non_retained_intron_5prime_end_250", (fiveprime_start, fiveprime_end),
             "low_coord" if strand == "+" else "high_coord"),
            ("non_retained_intron_3prime_end_250", (threeprime_start, threeprime_end),
             "high_coord" if strand == "+" else "low_coord"),
        ]:
            cs, ce, alen, trunc = clamp_window(rs, re, chrom_len)
            if alen < 10:
                continue
            seq = extract_sequence(genome_fasta, chrom, cs, ce, strand)
            if not seq:
                continue

            # Collect QC examples
            pos_count = sum(1 for x in qc_examples if x["strand"] == "+")
            neg_count = sum(1 for x in qc_examples if x["strand"] == "-")
            if (strand == "+" and pos_count < 20) or (strand == "-" and neg_count < 20):
                qc_examples.append({
                    "chrom": chrom,
                    "start_0based": start_0b,
                    "end_0based": end_0b,
                    "strand": strand,
                    "region_type": rtype,
                    "window_start_0based": cs,
                    "window_end_0based": ce,
                    "expected_orientation_check": expected_ori,
                })

            seq_idx += 1
            s1b = to_1based_closed(cs, ce)
            rows.append({
                "sequence_id": f"U3|NRI|{seq_idx:06d}|{rtype}|{gene_id}|{chrom}:{s1b[0]}-{s1b[1]}:{strand}",
                "source_universe": "Universe3",
                "event_id": "",
                "event_type": "non_retained_intron",
                "gene_id": gene_id,
                "gene_name": "",
                "transcript_id_if_available": info["sample_tx"],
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
                "notes": f"Per-transcript intron; {sup_count} supporting tx; length={end_0b-start_0b}bp",
                "sequence": seq,
            })

    logger.info("U3: %d sequences from %d unique introns", len(rows), len(items))

    # Write U3 strand QC examples
    if qc_examples:
        qc_path = output_dir / "qc" / "QC8_U3_strand_examples.tsv"
        qc_path.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(qc_examples).to_csv(qc_path, sep="\t", index=False)
        logger.info("U3 strand QC: %d examples -> %s", len(qc_examples), qc_path)

    return pd.DataFrame(rows)


def write_fasta_files(metadata_df: pd.DataFrame, fasta_dir: Path):
    """Write FASTA files organized by database x region mapping.

    RESCUE-ESE: only exonic regions (alt_exon_body, variable_exonic_segment, constitutive_exon_body)
    CISBP/ATtRACT: all regions
    """
    fasta_dir.mkdir(parents=True, exist_ok=True)

    # Group by region_class for RESCUE-ESE
    exonic_mask = metadata_df["region_class"] == "exonic"
    exonic_df = metadata_df[exonic_mask]

    # RESCUE-ESE FASTA: exonic regions only
    if len(exonic_df) > 0:
        rescue_path = fasta_dir / "rescue_ese_exonic_regions.fa"
        with open(rescue_path, "w") as fh:
            for _, row in exonic_df.iterrows():
                fh.write(f">{row['sequence_id']}\n{row['sequence']}\n")
        logger.info("Wrote RESCUE-ESE FASTA: %s (%d sequences)", rescue_path, len(exonic_df))

    # RBP (CISBP + ATtRACT) FASTA: all regions
    if len(metadata_df) > 0:
        rbp_path = fasta_dir / "rbp_all_regions.fa"
        with open(rbp_path, "w") as fh:
            for _, row in metadata_df.iterrows():
                fh.write(f">{row['sequence_id']}\n{row['sequence']}\n")
        logger.info("Wrote RBP all-regions FASTA: %s (%d sequences)", rbp_path, len(metadata_df))

    # Write per-universe/event_type/region_type FASTA files
    for (univ, etype, rtype), group in metadata_df.groupby(
        ["source_universe", "event_type", "region_type"]
    ):
        safe_etype = etype.replace("/", "_")
        safe_rtype = rtype.replace("/", "_")
        fname = f"{univ}_{safe_etype}_{safe_rtype}.fa"
        fpath = fasta_dir / fname
        with open(fpath, "w") as fh:
            for _, row in group.iterrows():
                fh.write(f">{row['sequence_id']}\n{row['sequence']}\n")

    # Count files written
    fa_files = list(fasta_dir.glob("*.fa"))
    logger.info("Total FASTA files written: %d", len(fa_files))


# ---------------------------------------------------------------------------
# FASTA per FIMO batch: organize by database × region mapping
# ---------------------------------------------------------------------------

RESCUE_ESE_EXONIC_REGIONS = {
    "alt_exon_body",
    "variable_exonic_segment",
    "variable_exonic_segment_between_competing_donors",
    "variable_exonic_segment_between_competing_acceptors",
    "constitutive_exon_body",
}


def write_fimo_fasta_files(metadata_df: pd.DataFrame, fasta_dir: Path):
    """Write FASTA files organized for FIMO batch runs.

    Mapping:
      rescue_ese__U1_exonic.fa      -> U1 exonic regions (RESCUE-ESE only)
      rescue_ese__U2_constitutive_exon.fa -> U2 constitutive exons (RESCUE-ESE)
      cisbp__U1_all_regions.fa      -> U1 all regions (CISBP)
      cisbp__U2_constitutive_exon.fa -> U2 constitutive exons (CISBP)
      cisbp__U3_non_retained_introns.fa -> U3 (CISBP)
      attract__U1_all_regions.fa    -> U1 all regions (ATtRACT)
      attract__U2_constitutive_exon.fa -> U2 (ATtRACT)
      attract__U3_non_retained_introns.fa -> U3 (ATtRACT)
    """
    fasta_dir.mkdir(parents=True, exist_ok=True)

    # Helper: write a group to a FASTA file
    def write_group(name, subset):
        if len(subset) == 0:
            return 0
        fpath = fasta_dir / f"{name}.fa"
        with open(fpath, "w") as fh:
            for _, row in subset.iterrows():
                fh.write(f">{row['sequence_id']}\n{row['sequence']}\n")
        return len(subset)

    u1 = metadata_df[metadata_df["source_universe"] == "Universe1"]
    u2 = metadata_df[metadata_df["source_universe"] == "Universe2"]
    u3 = metadata_df[metadata_df["source_universe"] == "Universe3"]

    # RESCUE-ESE: only exonic regions
    u1_exonic = u1[u1["region_type"].isin(RESCUE_ESE_EXONIC_REGIONS)]
    logger.info("RESCUE-ESE U1 exonic: %d sequences", len(u1_exonic))
    write_group("rescue_ese__U1_exonic", u1_exonic)
    write_group("rescue_ese__U2_constitutive_exon", u2)

    # CISBP: all regions
    write_group("cisbp__U1_all_regions", u1)
    write_group("cisbp__U2_constitutive_exon", u2)
    write_group("cisbp__U3_non_retained_introns", u3)

    # ATtRACT: all regions
    write_group("attract__U1_all_regions", u1)
    write_group("attract__U2_constitutive_exon", u2)
    write_group("attract__U3_non_retained_introns", u3)


def _write_coord_validation_examples(metadata_df: pd.DataFrame, qc_dir: Path):
    """Write coord_validation_examples.tsv for manual IGV/UCSC review.

    Samples from each event_type × region_type, up to 5 per combination.
    """
    u1 = metadata_df[metadata_df["source_universe"] == "Universe1"]
    if len(u1) == 0:
        return

    samples = []
    # SE: alt_exon_body (max 5)
    se_alt = u1[(u1["event_type"] == "SE") & (u1["region_type"] == "alt_exon_body")]
    samples.extend(se_alt.head(5).to_dict("records"))

    # A3: variable_exonic_segment (max 5)
    a3_var = u1[(u1["event_type"] == "A3") & (u1["region_type"].str.contains("variable_exonic"))]
    samples.extend(a3_var.head(5).to_dict("records"))

    # A5: variable_exonic_segment (max 5)
    a5_var = u1[(u1["event_type"] == "A5") & (u1["region_type"].str.contains("variable_exonic"))]
    samples.extend(a5_var.head(5).to_dict("records"))

    # RI: 5' and 3' ends (max 5 each)
    ri_5 = u1[(u1["event_type"] == "RI") & (u1["region_type"].str.contains("5prime"))]
    samples.extend(ri_5.head(5).to_dict("records"))
    ri_3 = u1[(u1["event_type"] == "RI") & (u1["region_type"].str.contains("3prime"))]
    samples.extend(ri_3.head(5).to_dict("records"))

    if not samples:
        return

    rows = []
    for s in samples:
        seq = str(s.get("sequence", ""))
        strand = str(s.get("strand", "+"))
        rows.append({
            "sequence_id": s.get("sequence_id", ""),
            "event_id": s.get("event_id", ""),
            "event_type": s.get("event_type", ""),
            "region_type": s.get("region_type", ""),
            "region_class": s.get("region_class", ""),
            "chrom": s.get("chrom", ""),
            "start_0based": s.get("start_0based", ""),
            "end_0based": s.get("end_0based", ""),
            "start_1based": s.get("start_1based", ""),
            "end_1based": s.get("end_1based", ""),
            "strand": strand,
            "actual_length": s.get("actual_length", ""),
            "expected_length": s.get("expected_length", ""),
            "truncated_window": s.get("truncated_window", ""),
            "sequence_first20nt": seq[:20] if len(seq) >= 20 else seq,
            "sequence_last20nt": seq[-20:] if len(seq) >= 20 else seq,
            "note": (
                "Positive-strand event; sequence is genomic orientation" if strand == "+"
                else "Negative-strand event; sequence is reverse-complemented and transcript-oriented"
            ),
        })

    out_path = qc_dir / "coord_validation_examples.tsv"
    pd.DataFrame(rows).to_csv(out_path, sep="\t", index=False)
    logger.info("Coord validation examples: %d -> %s", len(rows), out_path)
    logger.info("Please manually verify coord_validation_examples.tsv in IGV/UCSC before running the full pipeline.")


def main():
    parser = argparse.ArgumentParser(description="Extract scan windows for motif scanning")
    parser.add_argument("--event-table", required=True, type=Path,
                        help="AS event table (candidate_events_final.tsv)")
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--genome-fasta", required=True, type=Path)
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--dry-run-n", type=int, default=None,
                        help="Extract only N events per type for testing")
    parser.add_argument("--constitutive-exon-policy", type=str,
                        default="exclude_event_regions",
                        choices=["exclude_event_regions", "exclude_event_genes"],
                        help="Universe2 policy (default: exclude_event_regions)")
    parser.add_argument("--constitutive-min-tx-fraction", type=float, default=1.0,
                        help="Minimum fraction of transcripts an exon must appear in (default: 1.0)")
    parser.add_argument("--non-retained-intron-policy", type=str,
                        default="per_transcript",
                        choices=["per_transcript", "per_gene"],
                        help="Universe3 policy (default: per_transcript)")
    parser.add_argument("--tpm-only-table", type=Path, default=None,
                        help="Additional TPM-only event table (TPM>1 but PSI invalid)")
    parser.add_argument("--clean-output", action="store_true", default=False,
                        help="Remove existing FASTA/metadata before extraction to avoid stale files")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    metadata_dir = args.output_dir / "metadata"
    fasta_dir = args.output_dir / "fasta"
    qc_dir = args.output_dir / "qc"
    for d in [metadata_dir, fasta_dir, qc_dir]:
        d.mkdir(parents=True, exist_ok=True)

    if args.clean_output:
        import shutil
        for d in [fasta_dir, metadata_dir, qc_dir]:
            if d.exists():
                for f in d.glob("*"):
                    if f.is_file():
                        f.unlink()
        logger.info("Cleaned output directories: fasta, metadata, qc")

    # Load inputs
    logger.info("Loading event table: %s", args.event_table)
    sep = detect_sep(args.event_table)
    event_df = pd.read_csv(args.event_table, sep=sep, low_memory=False)
    logger.info("Events loaded: %d rows", len(event_df))

    logger.info("Loading GTF: %s", args.gtf)
    # Cache GTF exons as parquet for faster reload
    gtf_cache = args.gtf.parent / f".{args.gtf.name}.exons.parquet"
    if gtf_cache.exists() and (not args.dry_run_n or gtf_cache.stat().st_size > 0):
        logger.info("Loading cached GTF exons: %s", gtf_cache)
        gtf_exons = pd.read_parquet(gtf_cache)
    else:
        gtf_exons = parse_gtf_exons(args.gtf)
        gtf_exons.to_parquet(gtf_cache, index=False)
        logger.info("GTF exons cached: %s", gtf_cache)
    logger.info("GTF exons loaded: %d entries", len(gtf_exons))

    # For dry runs, filter GTF to only genes referenced by events being processed
    if args.dry_run_n:
        # Only keep genes from the events that will be in the dry-run subset
        supported = event_df[event_df["event_type"].isin(SUPPORTED_EVENT_SET)]
        dry_run_genes = set()
        for etype in SUPPORTED_EVENT_SET:
            subset = supported[supported["event_type"] == etype]
            for _, row in subset.head(args.dry_run_n).iterrows():
                try:
                    p = parse_event_id(str(row["event_id"]))
                    dry_run_genes.add(p["gene_id"])
                except ValueError:
                    pass
        if dry_run_genes:
            gtf_exons = gtf_exons[gtf_exons["gene_id"].isin(dry_run_genes)]
            logger.info("Dry-run: filtered GTF to %d entries (%d genes)",
                         len(gtf_exons), len(dry_run_genes))

    logger.info("Loading genome FASTA: %s", args.genome_fasta)
    genome_fasta = Fasta(str(args.genome_fasta))
    genome_sizes = chrom_sizes_from_fasta(args.genome_fasta)
    logger.info("Genome: %d chromosomes", len(genome_sizes))

    # Extract Universe1 (AS event windows)
    u1_meta, u1_failed = extract_event_windows(
        event_df, gtf_exons, genome_fasta, genome_sizes,
        args.output_dir, dry_run_n=args.dry_run_n
    )
    logger.info("Universe1 sequences extracted: %d", len(u1_meta))

    # Extract Universe2 (constitutive exons)
    u2_meta = extract_constitutive_exons(
        event_df, gtf_exons, genome_fasta, genome_sizes,
        args.output_dir, dry_run_n=args.dry_run_n,
        policy=args.constitutive_exon_policy,
        min_tx_fraction=args.constitutive_min_tx_fraction,
    )
    logger.info("Universe2 sequences extracted: %d", len(u2_meta))

    # Extract Universe3 (non-retained introns)
    u3_meta = extract_non_retained_introns(
        event_df, gtf_exons, genome_fasta, genome_sizes,
        args.output_dir, dry_run_n=args.dry_run_n,
        policy=args.non_retained_intron_policy,
    )
    logger.info("Universe3 sequences extracted: %d", len(u3_meta))

    # Extract TPM-only events if provided
    u1_tpm_only = pd.DataFrame()
    if args.tpm_only_table and args.tpm_only_table.exists():
        logger.info("Loading TPM-only event table: %s", args.tpm_only_table)
        tpm_only_df = pd.read_csv(args.tpm_only_table, sep="\t", low_memory=False)
        # Add event_type column if not present (parse from event_id)
        if "event_type" not in tpm_only_df.columns:
            from utils_gtf_fasta import EVENT_ID_RE
            tpm_only_df["event_type"] = tpm_only_df["event_id"].apply(
                lambda x: EVENT_ID_RE.match(str(x)).group("event_type")
                if EVENT_ID_RE.match(str(x)) else "NA"
            )
        tpm_only_df = tpm_only_df[tpm_only_df["event_type"].isin(SUPPORTED_EVENT_SET)]
        logger.info("TPM-only supported events: %d", len(tpm_only_df))
        u1_tpm_only, tpm_failed = extract_event_windows(
            tpm_only_df, gtf_exons, genome_fasta, genome_sizes,
            args.output_dir, dry_run_n=args.dry_run_n
        )
        # Tag as part of Universe1 with TPM-only source
        if len(u1_tpm_only) > 0:
            u1_tpm_only["source_universe"] = "Universe1"
            u1_tpm_only["source_table"] = "candidate_events_tpm_only"
            u1_tpm_only["notes"] = u1_tpm_only["notes"].astype(str) + "; TPM>1 but PSI invalid"
        logger.info("TPM-only sequences extracted: %d", len(u1_tpm_only))

    # Combine metadata (including TPM-only if present)
    meta_parts = [u1_meta, u2_meta, u3_meta]
    if len(u1_tpm_only) > 0:
        meta_parts.append(u1_tpm_only)
    all_meta = pd.concat(meta_parts, ignore_index=True)

    # Separate sequences from metadata
    seq_col = all_meta["sequence"].copy()
    metadata_cols = [c for c in all_meta.columns if c != "sequence"]
    metadata_df = all_meta[metadata_cols].copy()
    metadata_df["sequence"] = seq_col  # keep for FASTA writing

    # Write metadata
    meta_path = metadata_dir / "sequence_metadata.tsv"
    metadata_df.to_csv(meta_path, sep="\t", index=False)
    logger.info("Metadata written: %s (%d rows)", meta_path, len(metadata_df))

    # Write FASTA files
    write_fimo_fasta_files(metadata_df, fasta_dir)
    write_fasta_files(metadata_df, fasta_dir)

    # Write failed extractions
    if len(u1_failed) > 0:
        failed_path = qc_dir / "failed_sequence_extraction.tsv"
        u1_failed.to_csv(failed_path, sep="\t", index=False)
        logger.info("Failed extractions: %d -> %s", len(u1_failed), failed_path)

    # Write coordinate validation examples
    _write_coord_validation_examples(metadata_df, qc_dir)

    # Summary
    logger.info("=" * 60)
    logger.info("EXTRACTION SUMMARY")
    for univ_name, df in [("Universe1", u1_meta), ("Universe2", u2_meta), ("Universe3", u3_meta)]:
        logger.info("  %s: %d sequences", univ_name, len(df))
        if len(df) > 0:
            for etype in df["event_type"].unique():
                subset = df[df["event_type"] == etype]
                logger.info("    %s: %d", etype, len(subset))
    logger.info("  Total: %d sequences", len(metadata_df))
    logger.info("  Total unique sequences: %d", metadata_df["sequence_id"].nunique())


if __name__ == "__main__":
    main()
