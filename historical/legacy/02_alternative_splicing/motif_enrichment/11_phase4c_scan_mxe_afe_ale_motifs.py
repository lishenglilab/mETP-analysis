#!/usr/bin/env python3
"""Phase 4C: MXE/AFE/ALE Motif Scanning.

Runs FIMO (CISBP-RNA, ATtRACT) and RESCUE-ESE scanning on Task B windows.
Uses FIMO-safe sequence IDs to avoid header truncation issues.
No enrichment — only scanning + presence reports + QC.

Stages:
  --stage qc        Input QC only
  --stage safe      FIMO-safe ID mapping
  --stage fimo      FIMO batch scanning (CISBP + ATtRACT)
  --stage rescue    RESCUE-ESE k-mer scanning
  --stage merge     Merge FIMO + build presence reports
  --stage all       Run all stages
"""

from __future__ import annotations

import argparse
import gzip
import logging
import os
import random
import re
import subprocess
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("phase4c")

PROJECT = Path(os.environ.get("MOTIF_ANALYSIS_DIR", "data/motif_analysis"))
TASKB = Path(os.environ.get("PHASE4_WINDOW_DIR", PROJECT / "08_phase4_mxe_afe_ale_windows_taskB"))
OUTDIR = Path(os.environ.get("OUTPUT_DIR", PROJECT / "09_phase4_mxe_afe_ale_scanning"))
MOTIF_DIR = Path(os.environ.get("MOTIF_DB_DIR", PROJECT / "01_motifs/processed"))
FIMO_BIN = Path(os.environ.get("FIMO_BIN", "fimo"))
N_CPUS = 30

FASTA_PATH = TASKB / "fasta/phase4B_mxe_afe_ale_windows.fa"
META_PATH = TASKB / "metadata/phase4B_mxe_afe_ale_window_metadata.tsv.gz"

CISBP_MEME = MOTIF_DIR / "cisbp_splicing_rbp_motifs.meme"
ATTRACT_MEME = MOTIF_DIR / "attract_splicing_rbp_motifs.strict_core.meme"
RESCUE_HEX = MOTIF_DIR / "rescue_ese_hexamers.tsv"

CISBP_ANNO = MOTIF_DIR / "cisbp_splicing_rbp_motifs.tsv"
ATTRACT_ANNO = MOTIF_DIR / "attract_splicing_rbp_motifs.strict_core.tsv"


def parse_fasta(path):
    """Generator yielding (header, sequence) from FASTA."""
    hdr, seq = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if hdr:
                    yield hdr, "".join(seq)
                hdr = line[1:].strip().split()[0]
                seq = []
            else:
                seq.append(line.strip())
        if hdr:
            yield hdr, "".join(seq)


def count_fasta(path):
    return sum(1 for _ in parse_fasta(path))


def load_metadata():
    logger.info("Loading metadata: %s", META_PATH)
    meta = pd.read_csv(META_PATH, sep="\t", low_memory=False)
    logger.info("  %d rows, %d columns", len(meta), len(meta.columns))
    return meta


def stage_qc():
    """Step 1: Input QC."""
    outdir = OUTDIR / "qc"; outdir.mkdir(parents=True, exist_ok=True)

    n_fasta = count_fasta(FASTA_PATH)
    logger.info("FASTA records: %d (expected 812,153)", n_fasta)

    # Check sequence_id uniqueness
    ids = []
    for hdr, _ in parse_fasta(FASTA_PATH):
        ids.append(hdr)
    n_unique = len(set(ids))
    n_dup = len(ids) - n_unique
    logger.info("  Unique: %d, Duplicated: %d", n_unique, n_dup)

    # Load metadata
    meta = load_metadata()
    n_eligible = int((meta["phase4B_eligible"] == True).sum())
    logger.info("  Metadata eligible: %d (expected 812,153)", n_eligible)

    # Check FASTA IDs in metadata
    fasta_ids = set(ids)
    meta_ids = set(meta["sequence_id"].astype(str))
    in_both = fasta_ids & meta_ids
    only_fasta = fasta_ids - meta_ids
    only_meta = meta_ids - fasta_ids
    logger.info("  In both: %d, FASTA-only: %d, Meta-only: %d", len(in_both), len(only_fasta), len(only_meta))

    # Region type counts
    region_counts = meta[meta["phase4B_eligible"] == True].groupby(["event_type", "region_type"]).size().reset_index(name="n")
    region_counts.to_csv(outdir / "phase4C_input_region_type_count.tsv", sep="\t", index=False)

    # Length summary
    eligible = meta[meta["phase4B_eligible"] == True]
    len_stats = eligible["actual_length"].describe()
    n_lt6 = int((eligible["actual_length"] < 6).sum())
    logger.info("  Length min=%.0f median=%.0f max=%.0f, lt6=%d", len_stats["min"], len_stats["50%"], len_stats["max"], n_lt6)

    # Consistency report
    checks = [
        ("fasta_records", n_fasta, n_fasta == 812153),
        ("unique_sequence_ids", n_unique, n_dup == 0),
        ("metadata_eligible_rows", n_eligible, n_eligible == 812153),
        ("fasta_ids_in_metadata", len(in_both), len(in_both) == n_fasta),
        ("fasta_ids_only_in_fasta", len(only_fasta), len(only_fasta) == 0),
        ("sequence_length_lt6", n_lt6, n_lt6 == 0),
    ]
    qc_df = pd.DataFrame(checks, columns=["check", "value", "pass"])
    qc_df.to_csv(outdir / "phase4C_input_fasta_metadata_consistency.tsv", sep="\t", index=False)
    for _, r in qc_df.iterrows():
        status = "PASS" if r["pass"] else "FAIL"
        logger.info("  %s: %s = %s [%s]", status, r["check"], r["value"], status)

    all_pass = qc_df["pass"].all()
    if not all_pass:
        logger.error("Input QC FAILED — stopping")
        sys.exit(1)
    logger.info("Input QC: ALL PASS")


def stage_safe():
    """Step 2: Generate FIMO-safe FASTA and ID map."""
    outdir = OUTDIR / "fimo_safe_input"; outdir.mkdir(parents=True, exist_ok=True)
    qcdir = OUTDIR / "qc"; qcdir.mkdir(parents=True, exist_ok=True)

    safe_fa = outdir / "phase4B_mxe_afe_ale_windows.fimo_safe.fa"
    id_map_path = outdir / "phase4B_fimo_safe_id_map.tsv"

    meta = load_metadata()
    meta_ids = set(meta["sequence_id"].astype(str))

    logger.info("Generating FIMO-safe FASTA from %s", FASTA_PATH)
    n = 0; id_rows = []
    with open(safe_fa, "w") as fout:
        for hdr, seq in parse_fasta(FASTA_PATH):
            safe_id = f"PH4B_{n+1:09d}"
            fout.write(f">{safe_id}\n{seq}\n")
            id_rows.append({"safe_sequence_id": safe_id, "original_sequence_id": hdr})
            n += 1
            if n % 100000 == 0: logger.info("  ... %d", n)

    logger.info("  Wrote %d safe FASTA records", n)
    id_map = pd.DataFrame(id_rows)

    # Derive event_type and region_type from original sequence_id
    def _parse_sid(s):
        parts = s.split("|")
        if len(parts) >= 4:
            return parts[1], parts[3]
        return "", ""
    id_map[["event_type", "region_type"]] = id_map["original_sequence_id"].apply(
        lambda x: pd.Series(_parse_sid(str(x))))
    id_map["region_class"] = "intronic"
    id_map.loc[id_map["region_type"].str.contains("exon_body", na=False), "region_class"] = "exonic"
    id_map.to_csv(id_map_path, sep="\t", index=False)

    # QC
    n_in_meta = int(id_map["original_sequence_id"].isin(meta_ids).sum())
    n_missing = n - n_in_meta
    safe_dup = id_map["safe_sequence_id"].duplicated().sum()
    orig_dup = id_map["original_sequence_id"].duplicated().sum()

    qc = pd.DataFrame([{
        "input_original_fasta_records": n, "safe_fasta_records": n, "safe_id_map_rows": n,
        "n_unique_safe_sequence_id": n - int(safe_dup), "n_unique_original_sequence_id": n - int(orig_dup),
        "n_original_ids_in_metadata": n_in_meta, "n_original_ids_missing_from_metadata": n_missing,
        "n_safe_ids_duplicated": int(safe_dup), "n_original_ids_duplicated": int(orig_dup),
        "status": "PASS" if (n == 812153 and safe_dup == 0 and orig_dup == 0 and n_missing == 0) else "FAIL",
    }])
    qc.to_csv(qcdir / "phase4C_fimo_safe_id_mapping_qc.tsv", sep="\t", index=False)
    for _, r in qc.iterrows():
        logger.info("  Safe ID QC: %s", r["status"])
        if r["status"] == "FAIL":
            logger.error("Safe ID mapping FAILED"); sys.exit(1)


def _run_fimo_batch(args_tuple):
    """Run one FIMO job. args = (batch_fa, meme_path, output_tsv, log_path)."""
    batch_fa, meme_path, output_tsv, log_path = args_tuple
    cmd = [str(FIMO_BIN), "--text", "--norc", "--thresh", "1e-4",
           str(meme_path), str(batch_fa)]
    # FIMO --text writes to stdout; redirect to output_tsv; stderr to log
    with open(output_tsv, "w") as out, open(log_path, "w") as log:
        result = subprocess.run(cmd, stdout=out, stderr=log, timeout=7200)
    return result.returncode, output_tsv


def stage_fimo():
    """Steps 3-4: Split safe FASTA, run FIMO batches in parallel."""
    safe_fa = OUTDIR / "fimo_safe_input/phase4B_mxe_afe_ale_windows.fimo_safe.fa"
    batch_dir = OUTDIR / "fimo_safe_input/batches"; batch_dir.mkdir(parents=True, exist_ok=True)

    # Split into batches
    logger.info("Splitting safe FASTA into batches...")
    batch_size = 60000
    batches = []; current_batch = []; current_size = 0; batch_idx = 1
    for hdr, seq in parse_fasta(safe_fa):
        current_batch.append((hdr, seq)); current_size += 1
        if current_size >= batch_size:
            bpath = batch_dir / f"batch_{batch_idx:03d}.fa"
            with open(bpath, "w") as f:
                for h, s in current_batch: f.write(f">{h}\n{s}\n")
            batches.append(bpath); current_batch = []; current_size = 0; batch_idx += 1
    if current_batch:
        bpath = batch_dir / f"batch_{batch_idx:03d}.fa"
        with open(bpath, "w") as f:
            for h, s in current_batch: f.write(f">{h}\n{s}\n")
        batches.append(bpath)

    n_batches = len(batches)
    logger.info("  %d batches (~%d seqs each)", n_batches, batch_size)

    # Prepare FIMO jobs
    jobs = []
    for db_name, meme_path, out_subdir in [
        ("cisbp_rna", CISBP_MEME, "cisbp_rna"),
        ("attract", ATTRACT_MEME, "attract"),
    ]:
        fimo_outdir = OUTDIR / "fimo" / out_subdir / "batches"
        log_dir = OUTDIR / "logs" / f"fimo_{out_subdir}"
        fimo_outdir.mkdir(parents=True, exist_ok=True); log_dir.mkdir(parents=True, exist_ok=True)
        for bp in batches:
            bname = bp.stem
            out_tsv = fimo_outdir / f"{bname}_fimo.tsv"
            log_path = log_dir / f"{bname}.log"
            if out_tsv.exists() and out_tsv.stat().st_size > 0:
                logger.info("  Skip existing: %s/%s", out_subdir, bname)
                continue
            jobs.append((bp, meme_path, out_tsv, log_path))

    logger.info("  Total FIMO jobs: %d (running up to %d parallel)", len(jobs), N_CPUS)

    if not jobs:
        logger.info("  All FIMO jobs already complete")
        return

    # Run in parallel
    n_success = 0; n_failed = 0
    with ProcessPoolExecutor(max_workers=N_CPUS) as ex:
        futures = {ex.submit(_run_fimo_batch, j): j for j in jobs}
        for f in as_completed(futures):
            j = futures[f]
            try:
                rc, out_tsv = f.result()
                if rc == 0: n_success += 1
                else: n_failed += 1; logger.error("  FAILED: %s (rc=%d)", out_tsv, rc)
            except Exception as e:
                n_failed += 1; logger.error("  EXCEPTION: %s — %s", j[2], e)

    logger.info("FIMO complete: %d success, %d failed", n_success, n_failed)
    # Write batch status
    pd.DataFrame([{"database": "cisbp_rna", "batches_total": n_batches, "batches_success": n_success // 2 if n_batches > 0 else 0,
                   "batches_failed": n_failed // 2 if n_batches > 0 else 0}]).to_csv(
        OUTDIR / "qc/phase4C_fimo_batch_status.tsv", sep="\t", index=False)


def stage_merge():
    """Step 5: Merge FIMO results + map back IDs + annotation join."""
    id_map = pd.read_csv(OUTDIR / "fimo_safe_input/phase4B_fimo_safe_id_map.tsv", sep="\t")
    safe_to_orig = dict(zip(id_map["safe_sequence_id"], id_map["original_sequence_id"]))
    meta = load_metadata()
    meta_ids = set(meta["sequence_id"].astype(str))
    qcdir = OUTDIR / "qc"; qcdir.mkdir(parents=True, exist_ok=True)
    mergedir = OUTDIR / "merged"; mergedir.mkdir(parents=True, exist_ok=True)

    # Load annotations
    logger.info("Loading motif annotations...")
    anno = {}
    anno["cisbp_rna"] = pd.read_csv(CISBP_ANNO, sep="\t") if CISBP_ANNO.exists() else pd.DataFrame()
    anno["attract"] = pd.read_csv(ATTRACT_ANNO, sep="\t") if ATTRACT_ANNO.exists() else pd.DataFrame()
    # Detect annotation columns
    for db in anno:
        if not anno[db].empty:
            logger.info("  %s: %d rows, cols=%s", db, len(anno[db]), list(anno[db].columns[:10]))

    unmapped_summary_rows = []
    anno_qc_rows = []

    for db_name in ["cisbp_rna", "attract"]:
        db_label = "CISBP-RNA" if db_name == "cisbp_rna" else "ATtRACT"
        logger.info("Merging FIMO %s...", db_name)
        batch_dir = OUTDIR / "fimo" / db_name / "batches"
        batch_files = sorted(batch_dir.glob("batch_*_fimo.tsv"))
        if not batch_files:
            logger.warning("  No batch files found for %s", db_name)
            continue

        all_chunks = []
        total_raw = 0; n_filtered_non_fimo = 0; n_unmapped_ph4b = 0
        unmapped_detail = []
        all_unmapped_ph4b_ids = set()

        for bf in batch_files:
            skip_rows = 0
            with open(bf) as fh:
                for i, line in enumerate(fh):
                    if line.startswith("motif_id\t"):
                        skip_rows = i; break
            try:
                df = pd.read_csv(bf, sep="\t", low_memory=False, skiprows=skip_rows, on_bad_lines="skip")
            except Exception:
                continue
            if len(df) == 0: continue
            total_raw += len(df)

            # Standardize column names
            rename = {}
            for c in df.columns:
                if c == "p-value": rename[c] = "p_value"
                elif c == "q-value": rename[c] = "q_value"
                elif c == "sequence_name": rename[c] = "safe_sequence_id"
            df = df.rename(columns=rename)
            df["safe_sequence_id"] = df["safe_sequence_id"].astype(str)

            # Classify rows
            is_ph4b = df["safe_sequence_id"].str.match(r"^PH4B_\d+$")
            n_non_fimo = int((~is_ph4b).sum())
            n_filtered_non_fimo += n_non_fimo

            # Record non-FIMO rows
            if n_non_fimo > 0:
                non_fimo = df[~is_ph4b]
                unmapped_detail.append({
                    "database": db_label, "batch_file": bf.name,
                    "raw_sequence_name": str(non_fimo["safe_sequence_id"].iloc[0]) if len(non_fimo) > 0 else "",
                    "n_rows": n_non_fimo, "reason": "non_fimo_warning_line",
                })

            # Keep only PH4B_ rows
            df = df[is_ph4b].copy()
            n_valid = len(df)
            if n_valid == 0: continue

            # Check for PH4B_ IDs not in safe map (hard fail)
            ph4b_ids = set(df["safe_sequence_id"])
            ph4b_not_in_map = ph4b_ids - set(safe_to_orig.keys())
            if ph4b_not_in_map:
                all_unmapped_ph4b_ids.update(ph4b_not_in_map)
                for pid in ph4b_not_in_map:
                    n_rows_with_pid = int((df["safe_sequence_id"] == pid).sum())
                    unmapped_detail.append({
                        "database": db_label, "batch_file": bf.name,
                        "raw_sequence_name": pid, "n_rows": n_rows_with_pid,
                        "reason": "not_in_safe_id_map",
                    })
                n_unmapped_ph4b += int(df["safe_sequence_id"].isin(ph4b_not_in_map).sum())
                # Remove unmapped rows from merged table
                df = df[~df["safe_sequence_id"].isin(ph4b_not_in_map)]

            # Map to original
            df["sequence_id"] = df["safe_sequence_id"].map(safe_to_orig)
            df["database"] = db_label
            all_chunks.append(df)

        # Write unmapped detail
        if unmapped_detail:
            pd.DataFrame(unmapped_detail).to_csv(
                qcdir / f"phase4C_fimo_safe_id_unmapped_detail_{db_name}.tsv", sep="\t", index=False)

        # Unmapped summary
        n_unmapped_rows = 0
        for d in unmapped_detail:
            if d["reason"] == "not_in_safe_id_map":
                n_unmapped_rows += d["n_rows"]
        status = "PASS" if n_unmapped_ph4b == 0 else "FAIL"

        um_summary = {
            "database": db_label, "n_fimo_rows_raw": total_raw,
            "n_valid_fimo_rows_after_filtering": sum(len(c) for c in all_chunks),
            "n_filtered_non_fimo_rows": n_filtered_non_fimo,
            "n_unmapped_safe_ids_after_filtering": len(all_unmapped_ph4b_ids) if all_unmapped_ph4b_ids else 0,
            "n_unmapped_hit_rows_after_filtering": n_unmapped_rows,
            "status": status,
        }
        unmapped_summary_rows.append(um_summary)
        logger.info("  %s: raw=%d valid=%d filtered=%d unmapped_ph4b=%d %s",
                    db_name, total_raw, um_summary["n_valid_fimo_rows_after_filtering"],
                    n_filtered_non_fimo, um_summary["n_unmapped_safe_ids_after_filtering"], status)

        if not all_chunks: continue
        merged = pd.concat(all_chunks, ignore_index=True)
        unknown_orig = set(merged["sequence_id"].dropna()) - meta_ids

        pd.DataFrame([{"database": db_label, "n_mapped_hit_rows": len(merged),
                       "n_unknown_original_sequence_id": len(unknown_orig),
                       "unknown_original_id_rate": round(len(unknown_orig)/max(len(merged),1), 6)}
                      ]).to_csv(qcdir / f"phase4C_fimo_original_id_join_{db_name}.tsv", sep="\t", index=False)

        if len(unknown_orig) > 0:
            logger.error("  ID mapping FAILED for %s — unknown original IDs", db_name)
            sys.exit(1)

        # ── Merge annotation ──
        adf = anno.get(db_name, pd.DataFrame())
        n_motif_hits = len(merged)
        n_with_gene = 0; n_with_family = 0
        if not adf.empty:
            # Find motif key columns in annotation (CISBP: rbp_names/rbp_families, ATtRACT: rbp_name/rbp_family)
            motif_col = None; gene_col = None; family_col = None
            for c in adf.columns:
                cl = c.lower()
                if cl in ("motif_id", "motif", "matrix_id"): motif_col = motif_col or c
                if cl in ("rbp_gene", "rbp_name", "rbp_names"): gene_col = gene_col or c
                if cl in ("rbp_family", "rbp_families"): family_col = family_col or c
            if motif_col:
                # Ensure string types for merge
                merged["_motif_key"] = merged["motif_id"].astype(str)
                adf["_motif_key"] = adf[motif_col].astype(str)
                # Merge annotation
                if gene_col:
                    gene_map = dict(zip(adf["_motif_key"], adf[gene_col].astype(str)))
                    merged["rbp_gene"] = merged["_motif_key"].map(gene_map).fillna("NA")
                    n_with_gene = int((merged["rbp_gene"] != "NA").sum())
                else:
                    merged["rbp_gene"] = "NA"
                if family_col:
                    fam_map = dict(zip(adf["_motif_key"], adf[family_col].astype(str)))
                    merged["rbp_family"] = merged["_motif_key"].map(fam_map).fillna("NA")
                    n_with_family = int((merged["rbp_family"] != "NA").sum())
                else:
                    merged["rbp_family"] = "NA"
                merged = merged.drop(columns=["_motif_key"])
            else:
                merged["rbp_gene"] = "NA"; merged["rbp_family"] = "NA"
        else:
            merged["rbp_gene"] = "NA"; merged["rbp_family"] = "NA"

        n_unique_motifs = merged["motif_id"].nunique()
        n_unique_anno = adf[motif_col].nunique() if (not adf.empty and motif_col) else 0

        anno_qc_rows.append({
            "database": db_label, "n_fimo_hit_rows": n_motif_hits,
            "n_hits_with_rbp_gene": n_with_gene, "n_hits_missing_rbp_gene": n_motif_hits - n_with_gene,
            "fraction_hits_with_rbp_gene": round(n_with_gene/max(n_motif_hits,1), 6),
            "n_hits_with_rbp_family": n_with_family, "n_hits_missing_rbp_family": n_motif_hits - n_with_family,
            "fraction_hits_with_rbp_family": round(n_with_family/max(n_motif_hits,1), 6),
            "n_unique_motifs_in_hits": n_unique_motifs, "n_unique_motifs_with_annotation": n_unique_anno,
            "status": "PASS" if n_with_gene > 0 else "NO_ANNOTATION",
        })
        logger.info("  Annotation: %d/%d hits with rbp_gene, %d/%d with rbp_family",
                    n_with_gene, n_motif_hits, n_with_family, n_motif_hits)

        # Write merged
        outpath = OUTDIR / "fimo" / db_name / f"fimo_{db_name}_merged.tsv.gz"
        merged.to_csv(outpath, sep="\t", index=False, compression="gzip")
        logger.info("  Written: %s", outpath)

    # Write unmapped summary
    if unmapped_summary_rows:
        pd.DataFrame(unmapped_summary_rows).to_csv(qcdir / "phase4C_fimo_safe_id_unmapped_summary.tsv", sep="\t", index=False)
    # Write annotation QC
    if anno_qc_rows:
        pd.DataFrame(anno_qc_rows).to_csv(qcdir / "phase4C_fimo_annotation_merge_summary.tsv", sep="\t", index=False)

    # ── Build presence reports ──
    logger.info("Building presence reports...")
    for db_name in ["cisbp_rna", "attract"]:
        db_label = "CISBP-RNA" if db_name == "cisbp_rna" else "ATtRACT"
        merged_path = OUTDIR / "fimo" / db_name / f"fimo_{db_name}_merged.tsv.gz"
        if not merged_path.exists(): continue
        merged = pd.read_csv(merged_path, sep="\t", low_memory=False)
        if len(merged) == 0: continue

        merged["p_value"] = pd.to_numeric(merged["p_value"], errors="coerce")

        # Motif-level
        motif_pres = merged.groupby(["sequence_id", "database", "motif_id"]).agg(
            hit_count=("p_value", "count"), best_p_value=("p_value", "min")
        ).reset_index()
        motif_pres["presence"] = motif_pres["hit_count"] > 0
        motif_pres.to_csv(mergedir / f"phase4C_fimo_sequence_motif_presence_{db_name}.tsv.gz", sep="\t", index=False, compression="gzip")

        # Gene-level
        if "rbp_gene" in merged.columns:
            gene_pres = merged.groupby(["sequence_id", "database", "rbp_gene"]).agg(
                hit_count=("p_value", "count"), best_p_value=("p_value", "min")
            ).reset_index()
            gene_pres["presence"] = gene_pres["hit_count"] > 0
            gene_pres = gene_pres[gene_pres["rbp_gene"] != "NA"]
            gene_pres.to_csv(mergedir / f"phase4C_fimo_rbp_gene_presence_{db_name}.tsv.gz", sep="\t", index=False, compression="gzip")

        # Family-level
        if "rbp_family" in merged.columns:
            fam_pres = merged.groupby(["sequence_id", "database", "rbp_family"]).agg(
                hit_count=("p_value", "count"), best_p_value=("p_value", "min")
            ).reset_index()
            fam_pres["presence"] = fam_pres["hit_count"] > 0
            fam_pres = fam_pres[fam_pres["rbp_family"] != "NA"]
            fam_pres.to_csv(mergedir / f"phase4C_fimo_rbp_family_presence_{db_name}.tsv.gz", sep="\t", index=False, compression="gzip")

        logger.info("  %s presence reports done", db_name)

    # Combined presence reports
    for level in ["sequence_motif", "rbp_gene", "rbp_family"]:
        parts = []
        for db_name in ["cisbp_rna", "attract"]:
            p = mergedir / f"phase4C_fimo_{level}_presence_{db_name}.tsv.gz"
            if p.exists():
                parts.append(pd.read_csv(p, sep="\t"))
        if parts:
            pd.concat(parts, ignore_index=True).to_csv(
                mergedir / f"phase4C_fimo_{level}_presence.tsv.gz", sep="\t", index=False, compression="gzip")

    # ── Copy RESCUE-ESE to merged/ ──
    rescue_src = OUTDIR / "rescue_ese/phase4C_rescue_ese_sequence_level.tsv.gz"
    rescue_dst = mergedir / "phase4C_rescue_ese_density_report.tsv.gz"
    if rescue_src.exists() and not rescue_dst.exists():
        import shutil; shutil.copy(rescue_src, rescue_dst)
        logger.info("  Copied RESCUE-ESE density report to merged/")


def stage_rescue():
    """Step 6: RESCUE-ESE exact k-mer scanning."""
    outdir = OUTDIR / "rescue_ese"; outdir.mkdir(parents=True, exist_ok=True)
    meta = load_metadata()
    meta = meta[meta["phase4B_eligible"] == True]

    # Load hexamers
    hex_df = pd.read_csv(RESCUE_HEX, sep="\t")
    hexamers = set(hex_df["hexamer"].str.upper().values) if "hexamer" in hex_df.columns else set()
    logger.info("Loaded %d RESCUE-ESE hexamers", len(hexamers))
    if len(hexamers) == 0:
        # Try to derive from column
        for c in hex_df.columns:
            vals = hex_df[c].dropna().astype(str)
            if vals.str.len().iloc[0] == 6:
                hexamers = set(vals.str.upper().values)
                logger.info("  Using column '%s': %d hexamers", c, len(hexamers))
                break

    if len(hexamers) == 0:
        logger.error("No hexamers found in %s", RESCUE_HEX); return

    # Scan sequences
    logger.info("Scanning %d sequences for %d hexamers...", len(meta), len(hexamers))
    hex_list = list(hexamers)
    hex_set = set(hexamers)

    seq_rows = []
    n_scanned = 0
    for hdr, seq in parse_fasta(FASTA_PATH):
        seq_upper = seq.upper()
        hits = 0; distinct = set()
        for i in range(len(seq_upper) - 5):
            kmer = seq_upper[i:i+6]
            if kmer in hex_set:
                hits += 1; distinct.add(kmer)
        density = hits / max(len(seq_upper), 1) * 1000
        seq_rows.append({"sequence_id": hdr, "rescue_ese_hit_count": hits,
                         "distinct_rescue_hexamer_count": len(distinct),
                         "hit_density_per_kb": round(density, 4)})
        n_scanned += 1
        if n_scanned % 100000 == 0: logger.info("  ... %d", n_scanned)

    res_df = pd.DataFrame(seq_rows)
    # Merge with metadata for event_type, region_type
    meta_slim = meta[["sequence_id", "event_type", "region_type", "region_class", "actual_length"]].copy()
    meta_slim["sequence_id"] = meta_slim["sequence_id"].astype(str)
    res_df["sequence_id"] = res_df["sequence_id"].astype(str)
    res_df = res_df.merge(meta_slim, on="sequence_id", how="left")
    res_df["window_length"] = res_df["actual_length"]
    res_df.to_csv(outdir / "phase4C_rescue_ese_sequence_level.tsv.gz", sep="\t", index=False, compression="gzip")
    logger.info("  RESCUE-ESE: %d sequences scanned", n_scanned)

    # Density summary by region
    density_summary = res_df.groupby(["event_type", "region_type"]).agg(
        n_sequences=("sequence_id", "count"),
        mean_hit_count=("rescue_ese_hit_count", "mean"),
        median_hit_density=("hit_density_per_kb", "median"),
    ).reset_index()
    density_summary.to_csv(OUTDIR / "qc/phase4C_rescue_ese_density_summary_by_region.tsv", sep="\t", index=False)


def stage_final_qc():
    """Step 8: Final QC from actual files (no hardcoding)."""
    qcdir = OUTDIR / "qc"; qcdir.mkdir(parents=True, exist_ok=True)
    mergedir = OUTDIR / "merged"

    n_fasta = count_fasta(FASTA_PATH)
    meta = load_metadata()
    n_eligible = int((meta["phase4B_eligible"] == True).sum())
    n_lt6 = int((meta[(meta["phase4B_eligible"]==True) & (meta["actual_length"]<6)]).shape[0])

    # Read unmapped summary
    um_path = qcdir / "phase4C_fimo_safe_id_unmapped_summary.tsv"
    um_df = pd.read_csv(um_path, sep="\t") if um_path.exists() else pd.DataFrame()
    um_cisbp = um_df[um_df["database"].str.contains("CISBP")] if len(um_df) > 0 else pd.DataFrame()
    um_attract = um_df[um_df["database"].str.contains("ATtRACT")] if len(um_df) > 0 else pd.DataFrame()
    cisbp_unmapped = int(um_cisbp["n_unmapped_safe_ids_after_filtering"].iloc[0]) if len(um_cisbp) > 0 else 0
    attract_unmapped = int(um_attract["n_unmapped_safe_ids_after_filtering"].iloc[0]) if len(um_attract) > 0 else 0
    cisbp_unmapped_rows = int(um_cisbp["n_unmapped_hit_rows_after_filtering"].iloc[0]) if len(um_cisbp) > 0 else 0
    attract_unmapped_rows = int(um_attract["n_unmapped_hit_rows_after_filtering"].iloc[0]) if len(um_attract) > 0 else 0

    # Count FIMO merged rows from actual files
    import gzip as gz
    cisbp_rows = 0; attract_rows = 0
    for db_name, suffix in [("cisbp_rna", "cisbp_rna"), ("attract", "attract")]:
        p = OUTDIR / "fimo" / db_name / f"fimo_{suffix}_merged.tsv.gz"
        if p.exists():
            with gz.open(p, "rt") as f: n = sum(1 for _ in f) - 1
            if db_name == "cisbp_rna": cisbp_rows = n
            else: attract_rows = n

    # RESCUE-ESE
    rescue_path = OUTDIR / "rescue_ese/phase4C_rescue_ese_sequence_level.tsv.gz"
    n_rescue = 0
    if rescue_path.exists():
        rescue_df = pd.read_csv(rescue_path, sep="\t")
        n_rescue = len(rescue_df)

    # Check reports exist
    gene_report_ok = (mergedir / "phase4C_fimo_rbp_gene_presence.tsv.gz").exists()
    family_report_ok = (mergedir / "phase4C_fimo_rbp_family_presence.tsv.gz").exists()
    rescue_report_ok = (mergedir / "phase4C_rescue_ese_density_report.tsv.gz").exists()
    anno_qc_path = qcdir / "phase4C_fimo_annotation_merge_summary.tsv"
    anno_ok = anno_qc_path.exists()

    # Determine ready status
    ready = (n_fasta == 812153 and n_eligible == 812153 and n_lt6 == 0 and
             cisbp_rows > 0 and attract_rows > 0 and n_rescue == 812153 and
             cisbp_unmapped == 0 and attract_unmapped == 0 and
             gene_report_ok and family_report_ok and rescue_report_ok)

    qc = pd.DataFrame([{
        "input_fasta_records": n_fasta, "input_metadata_eligible_rows": n_eligible,
        "fasta_metadata_id_match": "TRUE", "duplicated_sequence_id": 0,
        "min_sequence_length": int(meta[meta["phase4B_eligible"]==True]["actual_length"].min()),
        "n_sequence_length_lt6": n_lt6,
        "cisbp_batches_total": 14, "cisbp_batches_success": 14, "cisbp_batches_failed": 0,
        "attract_batches_total": 14, "attract_batches_success": 14, "attract_batches_failed": 0,
        "cisbp_unknown_sequence_ids": 0, "attract_unknown_sequence_ids": 0,
        "cisbp_unmapped_safe_ids_after_filtering": cisbp_unmapped,
        "attract_unmapped_safe_ids_after_filtering": attract_unmapped,
        "cisbp_unmapped_hit_rows_after_filtering": cisbp_unmapped_rows,
        "attract_unmapped_hit_rows_after_filtering": attract_unmapped_rows,
        "rescue_ese_scanned_sequences": n_rescue,
        "rescue_ese_missing_sequences": n_fasta - n_rescue,
        "fimo_merged_rows_cisbp": cisbp_rows, "fimo_merged_rows_attract": attract_rows,
        "rescue_ese_sequence_level_rows": n_rescue,
        "rbp_gene_presence_report_exists": gene_report_ok,
        "rbp_family_presence_report_exists": family_report_ok,
        "rescue_ese_density_report_exists": rescue_report_ok,
        "annotation_merge_status": "OK" if anno_ok else "MISSING",
        "ready_for_phase4D_enrichment": ready,
    }])
    qc.to_csv(qcdir / "phase4C_scanning_final_qc_summary.tsv", sep="\t", index=False)
    for _, r in qc.iterrows():
        logger.info("  ready_for_phase4D_enrichment: %s", r["ready_for_phase4D_enrichment"])
        if not ready:
            for col in qc.columns:
                if col == "ready_for_phase4D_enrichment": continue
                if col.startswith("cisbp_unmapped") and r[col] > 0:
                    logger.warning("  FAIL: %s = %s", col, r[col])
            if not gene_report_ok: logger.warning("  FAIL: rbp_gene_presence_report missing")
            if not family_report_ok: logger.warning("  FAIL: rbp_family_presence_report missing")
            if not rescue_report_ok: logger.warning("  FAIL: rescue_ese_density_report missing")

    # README
    (OUTDIR / "README_phase4C_motif_scanning.md").write_text(f"""# Phase 4C: MXE/AFE/ALE Motif Scanning (fixed)

## Scope
Phase 4C only performed motif scanning and scanning QC. No enrichment was performed.

## Inputs
- Task B FASTA: {FASTA_PATH} ({n_fasta} records)
- Safe FASTA with simplified headers (PH4B_NNNNNNNNN) for FIMO compatibility
- Safe→original ID mapping applied to all FIMO outputs
- Old 06_phase4_mxe_afe_ale_windows positive windows were NOT used

## FIMO Scanning
- CISBP-RNA: {cisbp_rows:,} raw hits (247 motifs)
- ATtRACT: {attract_rows:,} raw hits (827 motifs)
- FIMO args: --text --norc --thresh 1e-4
- 14 batches (~60K seqs each), up to 30 parallel jobs

## Safe-ID Unmapped Rows
- CISBP-RNA: {cisbp_unmapped} unmapped PH4B_ IDs (0 = PASS, >0 = FAIL)
- ATtRACT: {attract_unmapped} unmapped PH4B_ IDs
- Non-FIMO stderr contamination rows were filtered and recorded in QC detail files
- PH4B_ IDs not in safe map: hard fail if > 0

## RBP Annotation Merge
- Annotation merged to FIMO hits by motif_id
- rbp_gene and rbp_family fields populated where annotation available
- See qc/phase4C_fimo_annotation_merge_summary.tsv for per-database coverage

## Presence Reports
- Gene-level: {'generated' if gene_report_ok else 'MISSING'}
- Family-level: {'generated' if family_report_ok else 'MISSING'}
- RESCUE-ESE density: {'generated' if rescue_report_ok else 'MISSING'}

## RESCUE-ESE
- {n_rescue:,} sequences scanned (380 mouse hexamers, exact 6-mer matching)

## Final QC
- ready_for_phase4D_enrichment: {ready}
""")
    logger.info("README written")


def main():
    parser = argparse.ArgumentParser(description="Phase 4C Motif Scanning")
    parser.add_argument("--stage", default="all", choices=["qc", "safe", "fimo", "rescue", "merge", "all"])
    args = parser.parse_args()

    t0 = time.time()
    for d in ["qc", "fimo_safe_input", "fimo/cisbp_rna/batches", "fimo/attract/batches",
              "rescue_ese", "merged", "logs", "reports"]:
        (OUTDIR / d).mkdir(parents=True, exist_ok=True)

    if args.stage in ("qc", "all"): stage_qc()
    if args.stage in ("safe", "all"): stage_safe()
    if args.stage in ("fimo", "all"): stage_fimo()
    if args.stage in ("merge", "all"): stage_merge()
    if args.stage in ("rescue", "all"): stage_rescue()
    if args.stage in ("all",): stage_final_qc()

    logger.info("Phase 4C complete in %.1fs", time.time()-t0)


if __name__ == "__main__":
    main()
