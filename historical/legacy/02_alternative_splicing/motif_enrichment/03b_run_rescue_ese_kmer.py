#!/usr/bin/env python
# Historical reference recipe. Paths are relative to a prepared scratch tree.
# See docs/historical-recipes.md for prerequisites and authority.
"""Run RESCUE-ESE exact 6-mer matching on exon-derived regions.

RESCUE-ESE hexamers cannot be reliably detected by FIMO at p<1e-4
(the p-value for an exact match is ~0.0003). This script uses
exact k-mer matching instead.

Output format is compatible with FIMO merged hits for downstream processing.

Usage:
  python historical/legacy/02_alternative_splicing/motif_enrichment/03b_run_rescue_ese_kmer.py \
    --hexamer-tsv data/motif_analysis/01_motifs/processed/rescue_ese_hexamers.tsv \
    --fasta-dir data/motif_analysis/02_sequences/fasta \
    --output-dir data/motif_analysis/03_fimo \
    --threads 4
"""

from __future__ import annotations

import argparse
import os
import logging
import time
from pathlib import Path

import pandas as pd
from tqdm import tqdm

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("run_rescue_ese_kmer")

# FASTA files to scan (exon-derived regions only)
RESCUE_ESE_FASTA_BATCHES = [
    ("rescue_ese__U1_exonic", "rescue_ese__U1_exonic.fa",
     "RESCUE-ESE on U1 exonic regions"),
    ("rescue_ese__U2_constitutive_exon", "rescue_ese__U2_constitutive_exon.fa",
     "RESCUE-ESE on U2 constitutive exons"),
]


def load_hexamers(tsv_path: Path) -> set[str]:
    """Load RESCUE-ESE hexamers from TSV file."""
    df = pd.read_csv(tsv_path, sep="\t")
    if "motif_sequence" in df.columns:
        hexamers = df["motif_sequence"].str.upper().tolist()
    else:
        hexamers = df.iloc[:, 2].str.upper().tolist()
    hexamer_set = set(h.upper() for h in hexamers if len(h) == 6)
    logger.info("Loaded %d unique 6-mer hexamers", len(hexamer_set))
    return hexamer_set


def scan_fasta(fasta_path: Path, hexamers: set[str]) -> pd.DataFrame:
    """Scan a FASTA file for exact hexamer matches.

    Returns DataFrame with FIMO-compatible columns.
    """
    rows = []
    seq_id = None
    seq = []
    seq_count = 0

    with open(fasta_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                # Process previous sequence
                if seq_id and seq:
                    full_seq = "".join(seq).upper()
                    seq_count += 1
                    for i in range(len(full_seq) - 5):
                        kmer = full_seq[i:i + 6]
                        if kmer in hexamers:
                            rows.append({
                                "database_name": "RESCUE-ESE",
                                "database_module": "exact_kmer",
                                "batch_id": fasta_path.stem,
                                "motif_id": f"RESCUE_ESE_{kmer}",
                                "motif_alt_id": kmer,
                                "sequence_id": seq_id,
                                "start": i + 1,
                                "stop": i + 6,
                                "strand": "+",
                                "score": 0.0,
                                "p_value": 0.0,
                                "q_value_if_available": None,
                                "matched_sequence": kmer,
                            })
                seq_id = line[1:].split()[0]  # remove '>' and take first word
                seq = []
            else:
                seq.append(line)

        # Last sequence
        if seq_id and seq:
            full_seq = "".join(seq).upper()
            seq_count += 1
            for i in range(len(full_seq) - 5):
                kmer = full_seq[i:i + 6]
                if kmer in hexamers:
                    rows.append({
                        "database_name": "RESCUE-ESE",
                        "database_module": "exact_kmer",
                        "batch_id": fasta_path.stem,
                        "motif_id": f"RESCUE_ESE_{kmer}",
                        "motif_alt_id": kmer,
                        "sequence_id": seq_id,
                        "start": i + 1,
                        "stop": i + 6,
                        "strand": "+",
                        "score": 0.0,
                        "p_value": 0.0,
                        "q_value_if_available": None,
                        "matched_sequence": kmer,
                    })

    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(
        description="RESCUE-ESE exact k-mer scanning (replaces FIMO for hexamers)")
    parser.add_argument("--hexamer-tsv", required=True, type=Path,
                        help="Path to rescue_ese_hexamers.tsv")
    parser.add_argument("--fasta-dir", required=True, type=Path,
                        help="Directory containing exon-derived FASTA files")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Output directory for hit files")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--clean-output", action="store_true", default=False,
                        help="Remove existing raw_hits before running")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    raw_hits_dir = args.output_dir / "raw_hits"
    raw_hits_dir.mkdir(parents=True, exist_ok=True)

    if args.clean_output:
        for f in raw_hits_dir.glob("rescue_ese__*"):
            if f.is_file():
                f.unlink()
        logger.info("Cleaned rescue_ese hit files from raw_hits")

    # Load hexamers
    hexamers = load_hexamers(args.hexamer_tsv)

    results = []
    for batch_id, fasta_name, description in RESCUE_ESE_FASTA_BATCHES:
        fasta_path = args.fasta_dir / fasta_name
        if not fasta_path.exists():
            logger.warning("FASTA not found (skipping): %s", fasta_path)
            continue

        logger.info("=" * 60)
        logger.info("Running: %s", description)
        logger.info("  FASTA: %s", fasta_path)

        start_time = time.time()
        hits_df = scan_fasta(fasta_path, hexamers)
        elapsed = time.time() - start_time

        output_path = raw_hits_dir / f"{batch_id}.tsv"
        hits_df.to_csv(output_path, sep="\t", index=False)
        n_seq = hits_df["sequence_id"].nunique() if len(hits_df) > 0 else 0
        logger.info("  %d hits in %d sequences (%.1fs) -> %s",
                     len(hits_df), n_seq, elapsed, output_path.name)

        results.append({
            "batch_id": batch_id,
            "description": description,
            "fasta_file": fasta_name,
            "output_file": output_path.name,
            "n_hits": len(hits_df),
            "n_sequences_with_hits": n_seq,
            "success": True,
        })

    # Summary
    summary_path = args.output_dir / "rescue_ese_kmer_batch_summary.tsv"
    summary_df = pd.DataFrame(results)
    summary_df.to_csv(summary_path, sep="\t", index=False)
    logger.info("Summary: %s", summary_path)

    total_hits = sum(r["n_hits"] for r in results)
    logger.info("RESCUE-ESE k-mer scan complete: %d total hits", total_hits)


if __name__ == "__main__":
    main()
