#!/usr/bin/env python3
"""Audit project inputs and saved AlphaGenome task outputs.

Purpose:
  Check that required project input tables, reference outputs, and saved
  AlphaGenome task result directories are present and internally consistent.

Required inputs:
  --root with project input tables and alphagenome_raw_results/,
  --reference-dir containing outputs from script 00.

Main outputs:
  task_file_inventory.tsv, audit_errors.tsv,
  missing_or_incomplete_tasks.tsv, and input_audit_summary.json in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only audits existing local
  inputs and saved result files.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path
from typing import Any, Optional

import pandas as pd

REQUIRED_TASK_FILES = [
    "task_metadata.json",
    "sequence_metadata.json",
    "splice_sites.values.npz",
    "splice_sites.metadata.tsv",
    "splice_junctions.values.npz",
    "splice_junctions.junctions.tsv",
    "splice_junctions.metadata.tsv",
    "task_summary.json",
]

BLOCKING_AUDIT_FILES = [
    "failed_tasks_to_rerun.tsv",
    "checksum_failed_files.tsv",
    "coordinate_abnormal_tasks.tsv",
    "duplicated_manifest_task_ids.tsv",
    "duplicated_result_task_dirs.tsv",
    "duplicated_tasks.tsv",
]

CORE_INPUT_FILES = [
    "all_events_qc.tsv",
    "candidate_events_for_alphagenome_whole_gene.tsv",
    "candidate_events_raw.tsv",
    "candidate_gene_coordinates.tsv",
    "flair.quantify.tpm.tsv",
    "isoforms.gtf",
    "mergeEvents.ioe",
    "project_events.psi",
    "qc_summary.json",
    "sequence_manifest.tsv",
    "alphagenome_whole_gene_intervals.tsv",
    "gencode.vM29.primary_assembly.annotation.gtf",
    "groupInfo.RDS",
]


def add_issue(rows: list[dict[str, Any]], severity: str, check: str, message: str, **extra: Any) -> None:
    row = {"severity": severity, "check": check, "message": message}
    row.update(extra)
    rows.append(row)


def parse_batch_dir_name(path: Path) -> Optional[dict[str, Any]]:
    m = re.match(r"batch_(\d+)_rank_(\d+)_(\d+)$", path.name)
    if not m:
        return None
    return {
        "batch_number": int(m.group(1)),
        "rank_start": int(m.group(2)),
        "rank_end": int(m.group(3)),
    }


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 1: Audit inputs")
    parser.add_argument("--root", required=True, type=Path, help="Root data directory")
    parser.add_argument("--reference-dir", required=True, type=Path, help="Reference output directory from 00")
    parser.add_argument("--outdir", required=True, type=Path, help="Output directory for audit files")
    parser.add_argument("--allow-incomplete", action="store_true", help="Allow incomplete audit results")
    args = parser.parse_args(argv)

    root = args.root
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    errors: list[dict[str, Any]] = []
    warnings: list[dict[str, Any]] = []

    # ── 1. Core input file check ──
    print("Checking core input files...")
    for fname in CORE_INPUT_FILES:
        fpath = root / fname
        if fname.endswith("/"):
            if not fpath.is_dir():
                add_issue(errors, "error", "core_input_missing", f"Directory missing: {fname}")
            continue
        if not fpath.exists():
            add_issue(errors, "error", "core_input_missing", f"File missing: {fname}")
        elif fpath.stat().st_size == 0:
            add_issue(errors, "error", "core_input_empty", f"File is empty: {fname}")

    # ── 2. Check reference outputs ──
    print("Checking reference outputs...")
    ref_files = [
        "sample_metadata.tsv",
        "sample_metadata_qc.json",
        "gencode_vM29_annotated_junctions.unique.tsv",
    ]
    for fname in ref_files:
        fpath = args.reference_dir / fname
        if not fpath.exists():
            add_issue(errors, "error", "reference_missing", f"Reference file missing: {fname}")
        elif fpath.stat().st_size == 0:
            add_issue(errors, "error", "reference_empty", f"Reference file is empty: {fname}")

    # ── 3. Check gencode GTF and groupInfo.RDS existence ──
    gtf_path = root / "gencode.vM29.primary_assembly.annotation.gtf"
    if not gtf_path.exists():
        add_issue(errors, "error", "gencode_gtf_missing", "GENCODE GTF file missing")
    else:
        print(f"GENCODE GTF: {gtf_path.stat().st_size / 1e9:.2f} GB")

    rds_path = root / "groupInfo.RDS"
    if not rds_path.exists():
        add_issue(errors, "error", "rds_missing", "groupInfo.RDS missing")

    # ── 4. Check audit_full_deep ──
    print("Checking audit_full_deep...")
    audit_dir = root / "audit_full_deep"
    if audit_dir.is_dir():
        blocking_errors = False
        for fname in BLOCKING_AUDIT_FILES:
            fpath = audit_dir / fname
            if fpath.exists():
                if fpath.stat().st_size > 0:
                    # Check if file has data rows > 0
                    try:
                        df = pd.read_csv(fpath, sep="\t", nrows=5)
                        if len(df) > 0:
                            blocking_errors = True
                            add_issue(errors, "error", "audit_blocking", f"Blocking audit file has data: {fname}", path=str(fpath), n_rows=int(len(df)))
                    except Exception:
                        pass
        if blocking_errors and not args.allow_incomplete:
            print("FATAL: Blocking audit errors found and --allow-incomplete not set", file=sys.stderr)
            # Continue to collect all issues before potentially stopping
    else:
        add_issue(warnings, "warning", "audit_dir_missing", "audit_full_deep directory not found")

    # ── 5. AlphaGenome task file inventory ──
    print("Building task file inventory...")
    raw_results = root / "alphagenome_raw_results"
    batch_dirs = sorted(p for p in raw_results.iterdir() if p.is_dir() and re.match(r"batch_\d+_rank_\d+_\d+$", p.name))

    total_tasks = 0
    complete_tasks = 0
    inventory_rows = []
    incomplete_rows = []

    for batch_dir in batch_dirs:
        parsed = parse_batch_dir_name(batch_dir)
        task_dirs = sorted(p for p in batch_dir.iterdir() if p.is_dir() and p.name.startswith("task_"))

        for task_dir in task_dirs:
            total_tasks += 1
            missing_files = []
            zero_size_files = []
            for fname in REQUIRED_TASK_FILES:
                fpath = task_dir / fname
                if not fpath.exists():
                    missing_files.append(fname)
                elif fpath.stat().st_size <= 0:
                    zero_size_files.append(fname)

            is_complete = len(missing_files) == 0 and len(zero_size_files) == 0
            if is_complete:
                complete_tasks += 1
            else:
                incomplete_rows.append({
                    "task_dir": str(task_dir.relative_to(raw_results)),
                    "batch_id": parsed["batch_number"] if parsed else "",
                    "missing_files": ",".join(missing_files),
                    "zero_size_files": ",".join(zero_size_files),
                })

            inventory_rows.append({
                "batch_dir": batch_dir.name,
                "batch_number": parsed["batch_number"] if parsed else "",
                "task_dir": task_dir.name,
                "task_dir_path": str(task_dir),
                "is_complete": is_complete,
                "n_missing_files": len(missing_files),
                "n_zero_size_files": len(zero_size_files),
                "missing_files": ",".join(missing_files),
                "zero_size_files": ",".join(zero_size_files),
            })

    # ── 6. Check prioritized_whole_gene_tasks ──
    print("Checking prioritized_whole_gene_tasks...")
    prioritized_dir = root / "prioritized_whole_gene_tasks"
    if prioritized_dir.is_dir():
        for f in ["ranked_alphagenome_whole_gene_tasks.tsv", "prioritization_summary.json"]:
            if not (prioritized_dir / f).exists():
                add_issue(warnings, "warning", "prioritized_file_missing", f"Prioritized file missing: {f}")
    else:
        add_issue(warnings, "warning", "prioritized_dir_missing", "prioritized_whole_gene_tasks directory not found")

    # ── Write outputs ──
    pd.DataFrame(inventory_rows).to_csv(outdir / "task_file_inventory.tsv", sep="\t", index=False)
    pd.DataFrame(incomplete_rows).to_csv(outdir / "missing_or_incomplete_tasks.tsv", sep="\t", index=False)

    n_errors = len([e for e in errors if e["severity"] == "error"])
    n_warnings = len(warnings)

    audit_summary = {
        "all_core_inputs_present": n_errors == 0 or all(e["check"] != "core_input_missing" for e in errors),
        "n_core_inputs_checked": len(CORE_INPUT_FILES),
        "n_core_inputs_missing": len([e for e in errors if e["check"] == "core_input_missing"]),
        "n_reference_files_missing": len([e for e in errors if e["check"] == "reference_missing"]),
        "n_audit_blocking_errors": len([e for e in errors if e["check"] == "audit_blocking"]),
        "n_total_alpha_tasks": total_tasks,
        "n_complete_tasks": complete_tasks,
        "n_incomplete_tasks": len(incomplete_rows),
        "n_batch_dirs_found": len(batch_dirs),
        "n_warnings": n_warnings,
        "n_errors": n_errors,
        "allow_incomplete": args.allow_incomplete,
        "audit_status": "fail" if n_errors > 0 and not args.allow_incomplete else ("pass_with_warnings" if n_warnings else "pass"),
    }

    with open(outdir / "input_audit_summary.json", "w", encoding="utf-8") as fh:
        json.dump(audit_summary, fh, indent=2, ensure_ascii=False, default=str)

    add_issue(errors, "info", "audit_complete", f"Audit complete: {audit_summary['audit_status']}")
    pd.DataFrame(errors).to_csv(outdir / "audit_errors.tsv", sep="\t", index=False)

    print(json.dumps(audit_summary, indent=2, ensure_ascii=False))

    if audit_summary["audit_status"] == "fail":
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
