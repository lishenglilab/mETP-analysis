#!/usr/bin/env python
"""Run FIMO in batches according to database × region mapping rules.

Mapping rules:
  RESCUE-ESE: only exon-derived regions (U1 exonic, U2 constitutive exon)
  CISBP-RNA:  all regions (U1 all, U2 constitutive exon, U3 non-retained introns)
  ATtRACT:    all regions (U1 all, U2 constitutive exon, U3 non-retained introns)

Usage:
  python historical/legacy/02_alternative_splicing/motif_enrichment/03_run_fimo_or_kmer_scan.py \
    --motif-dir data/motif_analysis/01_motifs/processed \
    --fasta-dir data/motif_analysis/02_sequences/fasta \
    --output-dir data/motif_analysis/03_fimo \
    --fimo-bin fimo \
    --threads 4
"""

from __future__ import annotations

import argparse
import logging
import os
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("run_fimo")


# Database x region FIMO batches (CISBP + ATtRACT only)
# RESCUE-ESE uses exact k-mer matching via 03b_run_rescue_ese_kmer.py
FIMO_BATCHES = [
    ("cisbp__U1_all_regions", "cisbp_splicing_rbp_motifs.meme", "cisbp__U1_all_regions.fa",
     "CISBP-RNA on U1 all regions"),
    ("cisbp__U2_constitutive_exon", "cisbp_splicing_rbp_motifs.meme", "cisbp__U2_constitutive_exon.fa",
     "CISBP-RNA on U2 constitutive exons"),
    ("cisbp__U3_non_retained_introns", "cisbp_splicing_rbp_motifs.meme", "cisbp__U3_non_retained_introns.fa",
     "CISBP-RNA on U3 non-retained introns"),
    ("attract__U1_all_regions", "attract_splicing_rbp_motifs.meme", "attract__U1_all_regions.fa",
     "ATtRACT on U1 all regions"),
    ("attract__U2_constitutive_exon", "attract_splicing_rbp_motifs.meme", "attract__U2_constitutive_exon.fa",
     "ATtRACT on U2 constitutive exons"),
    ("attract__U3_non_retained_introns", "attract_splicing_rbp_motifs.meme", "attract__U3_non_retained_introns.fa",
     "ATtRACT on U3 non-retained introns"),
]


def check_fimo(fimo_bin: str) -> str:
    """Verify FIMO is available and return version string."""
    try:
        result = subprocess.run([fimo_bin, "--version"], capture_output=True, text=True, timeout=30)
        version = result.stdout.strip() or result.stderr.strip()
        logger.info("FIMO version: %s", version)
        return version
    except FileNotFoundError:
        logger.error("FIMO binary not found: %s", fimo_bin)
        logger.error("Install MEME Suite: conda install -c bioconda meme")
        sys.exit(1)
    except Exception as e:
        logger.error("FIMO check failed: %s", e)
        sys.exit(1)


def run_fimo_batch(
    batch_id: str,
    motif_file: Path,
    fasta_file: Path,
    output_file: Path,
    log_file: Path,
    fimo_bin: str,
    thresh: float = 1e-4,
) -> bool:
    """Run a single FIMO batch. Returns True on success."""
    if not motif_file.exists():
        logger.error("Motif file not found: %s", motif_file)
        return False

    if not fasta_file.exists():
        logger.warning("FASTA file not found (skipping): %s", fasta_file)
        return False

    # Count sequences in FASTA
    seq_count = 0
    with open(fasta_file, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                seq_count += 1
    if seq_count == 0:
        logger.warning("FASTA file has no sequences (skipping): %s", fasta_file)
        return False

    logger.info("Batch %s: %d sequences, motif=%s", batch_id, seq_count, motif_file.name)

    cmd = [
        fimo_bin,
        "--text",
        "--norc",  # All FASTA sequences are transcript-oriented; scan only this strand
        "--thresh", str(thresh),
        "--verbosity", "1",
        str(motif_file),
        str(fasta_file),
    ]

    start_time = time.time()
    try:
        with open(output_file, "w") as out_fh, open(log_file, "w") as log_fh:
            result = subprocess.run(
                cmd,
                stdout=out_fh,
                stderr=log_fh,
                timeout=86400,  # 24 hour timeout
            )
        elapsed = time.time() - start_time

        if result.returncode != 0:
            logger.error("Batch %s FAILED (returncode=%d, elapsed=%.1fs)", batch_id, result.returncode, elapsed)
            # Show last few lines of stderr
            with open(log_file, "r") as lf:
                lines = lf.readlines()
                for line in lines[-5:]:
                    logger.error("  stderr: %s", line.rstrip())
            return False

        # Count hits in output
        hit_count = 0
        with open(output_file, "r") as fh:
            for line in fh:
                if not line.startswith("#") and line.strip():
                    hit_count += 1
        # Subtract header line
        hit_count = max(0, hit_count - 1)

        logger.info("Batch %s: %d hits in %.1fs", batch_id, hit_count, elapsed)
        return True

    except subprocess.TimeoutExpired:
        logger.error("Batch %s TIMED OUT", batch_id)
        return False
    except Exception as e:
        logger.error("Batch %s error: %s", batch_id, e)
        return False


def main():
    parser = argparse.ArgumentParser(description="Run FIMO motif scanning in batches")
    parser.add_argument("--motif-dir", required=True, type=Path,
                        help="Directory containing processed MEME motif files")
    parser.add_argument("--fasta-dir", required=True, type=Path,
                        help="Directory containing FASTA files for scanning")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Output directory for FIMO results")
    parser.add_argument("--fimo-bin", default="fimo", type=str,
                        help="Path to FIMO binary")
    parser.add_argument("--thresh", type=float, default=1e-4,
                        help="p-value threshold (default: 1e-4)")
    parser.add_argument("--threads", type=int, default=1,
                        help="Number of threads (not used by FIMO directly)")
    parser.add_argument("--clean-output", action="store_true", default=False,
                        help="Remove existing raw_hits and logs before running")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    raw_hits_dir = args.output_dir / "raw_hits"
    logs_dir = args.output_dir / "logs"
    raw_hits_dir.mkdir(parents=True, exist_ok=True)
    logs_dir.mkdir(parents=True, exist_ok=True)

    if args.clean_output:
        import shutil
        for d in [raw_hits_dir, logs_dir]:
            if d.exists():
                for f in d.glob("*"):
                    if f.is_file():
                        f.unlink()
        logger.info("Cleaned output directories: raw_hits, logs")

    # Check FIMO
    fimo_version = check_fimo(args.fimo_bin)

    # Run batches
    results = []
    for batch_id, meme_name, fasta_name, description in FIMO_BATCHES:
        motif_file = args.motif_dir / meme_name
        fasta_file = args.fasta_dir / fasta_name
        output_file = raw_hits_dir / f"{batch_id}.tsv"
        log_file = logs_dir / f"{batch_id}.log"

        logger.info("=" * 60)
        logger.info("Running: %s", description)
        logger.info("  Motif: %s", motif_file)
        logger.info("  FASTA: %s", fasta_file)
        logger.info("  Output: %s", output_file)

        success = run_fimo_batch(
            batch_id, motif_file, fasta_file, output_file, log_file,
            args.fimo_bin, args.thresh
        )

        results.append({
            "batch_id": batch_id,
            "description": description,
            "motif_file": str(meme_name),
            "fasta_file": str(fasta_name),
            "output_file": str(output_file.name),
            "success": success,
        })

    # Write batch run summary
    summary_path = args.output_dir / "fimo_batch_summary.tsv"
    import pandas as pd
    summary_df = pd.DataFrame(results)
    summary_df.to_csv(summary_path, sep="\t", index=False)
    logger.info("Batch summary written: %s", summary_path)

    # Final summary
    n_success = sum(1 for r in results if r["success"])
    n_total = len(results)
    logger.info("=" * 60)
    logger.info("FIMO RUN COMPLETE: %d/%d batches succeeded", n_success, n_total)
    if n_success < n_total:
        logger.warning("Failed batches: %s",
                       ", ".join(r["batch_id"] for r in results if not r["success"]))


if __name__ == "__main__":
    main()
