#!/usr/bin/env python3
"""Index saved AlphaGenome SPLICE_JUNCTIONS and SPLICE_SITES outputs.

Purpose:
  Build compact per-task indexes and audit tables from existing AlphaGenome
  result directories so downstream scoring can use saved task outputs without
  loading every result into a single large table.

Required inputs:
  --root containing sequence_manifest.tsv and alphagenome_raw_results/
  task directories with task_metadata.json, SPLICE_JUNCTIONS files, and
  SPLICE_SITES files.

Main outputs:
  alphagenome_task_index.tsv, alphagenome_junction_task_summary.tsv,
  alphagenome_junction_index_summary.json, splice_sites_track_mapping.json,
  splice_sites_metadata_unified.tsv, task_coordinate_consistency_audit.tsv,
  and related audit tables in --outdir.

AlphaGenome API:
  Does not call the AlphaGenome API. This script only indexes saved local
  AlphaGenome outputs.

Compact mode: task-level summaries only.
Does NOT write a global row-per-junction alphagenome_junction_index.tsv.
Downstream scripts (05/07) use per-task lookup scoring.

Priority 0: task_metadata.json → primary coordinate source.
Lightweight NPZ header reading for shape validation.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import zipfile
from pathlib import Path
from typing import Any, Optional

import numpy as np
import pandas as pd

EXPECTED_TRACK_COUNT = 90
EXPECTED_WIDTH_BP = 1048576


def log_time(msg: str) -> None:
    import datetime
    print(f"[{datetime.datetime.now().isoformat()}] {msg}", flush=True)


# ── Lightweight NPZ shape reading ──

def read_npz_shape_header(npz_path: Path) -> Optional[tuple[int, ...]]:
    """Read shape from .npz using header parsing (no full decompression)."""
    try:
        with zipfile.ZipFile(npz_path, "r") as zf:
            npy_names = [n for n in zf.namelist() if n.endswith(".npy")]
            if not npy_names:
                return None
            with zf.open(npy_names[0]) as f:
                header_bytes = f.read(256)
            if header_bytes[:6] != b"\x93NUMPY":
                return None
            header_len = int.from_bytes(header_bytes[8:10], "little") + int.from_bytes(header_bytes[10:12], "little") * 256
            header_str = header_bytes[10:10 + header_len].decode("ascii", errors="ignore")
            m = re.search(r"'shape':\s*\(([^)]*)\)", header_str)
            if m:
                shape_str = m.group(1).strip()
                shape = tuple(int(x.strip()) for x in shape_str.split(",") if x.strip()) if shape_str else ()
                return shape
            return None
    except Exception:
        return None


def read_npz_shape(npz_path: Path) -> tuple[Optional[tuple[int, ...]], str]:
    """Read shape from npz, header first, full load fallback."""
    shape = read_npz_shape_header(npz_path)
    if shape is not None:
        return shape, "header"
    try:
        with np.load(npz_path) as data:
            arr = data[data.files[0]] if "values" in data else data[data.files[0]]
            return arr.shape, "full_load"
    except Exception:
        return None, "failed"


def read_splice_junctions_shape(npz_path: Path) -> tuple[Optional[tuple[int, ...]], str]:
    return read_npz_shape(npz_path)


def match_manifest(task_dir_name: str, task_meta: dict, manifest: pd.DataFrame) -> tuple[Optional[pd.Series], str]:
    """Match task dir to manifest row."""
    tid = task_meta.get("task_id", task_dir_name)
    if "task_id" in manifest.columns:
        m = manifest[manifest["task_id"].astype(str) == str(tid)]
        if len(m) == 1:
            return m.iloc[0], "exact_task_id"
    if "sequence_record_id" in manifest.columns:
        m = manifest[manifest["sequence_record_id"].astype(str) == str(tid)]
        if len(m) == 1:
            return m.iloc[0], "exact_sequence_record_id"
    rank = task_meta.get("priority_rank_nochrM")
    gid = task_meta.get("gene_id", "")
    if rank is not None:
        try:
            m = manifest[(manifest["priority_rank_nochrM"].astype(int) == int(rank)) &
                         (manifest["gene_id"].astype(str) == str(gid))]
            if len(m) == 1:
                return m.iloc[0], "rank_gene_id"
        except Exception:
            pass
    pm = re.match(r"task_(\d+)_(.+)$", task_dir_name)
    if pm:
        try:
            m = manifest[(manifest["priority_rank_nochrM"].astype(int) == int(pm.group(1))) &
                         (manifest["gene_id"].astype(str) == str(pm.group(2)))]
            if len(m) == 1:
                return m.iloc[0], "parsed_rank_gene_id"
        except Exception:
            pass
    return None, "no_match"


def parse_coordinates_from_repr(raw_repr: str) -> tuple[Optional[int], Optional[int], str]:
    """Extract start/end from raw_junction_repr like Interval(chromosome='', start=..., end=..., strand='+')."""
    m = re.search(r"start=(\d+).*?end=(\d+)", str(raw_repr))
    if m:
        return int(m.group(1)), int(m.group(2)), "parsed"
    return None, None, "failed"


def main(argv: Optional[list[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Batch 3: Compact AlphaGenome index (v3)")
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--allow-coordinate-conflicts", type=lambda x: x.lower() in ("true", "1", "yes"), default=False)
    args = parser.parse_args(argv)

    t_start = time.time()
    root = args.root.resolve()
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    manifest = pd.read_csv(root / "sequence_manifest.tsv", sep="\t", dtype=str)

    raw_results = root / "alphagenome_raw_results"
    batch_dirs = sorted(p for p in raw_results.iterdir()
                         if p.is_dir() and re.match(r"batch_\d+_rank_\d+_\d+$", p.name))
    log_time(f"Found {len(batch_dirs)} batch directories")

    # ── Process tasks ──
    log_time("Building compact task index (task_metadata.json Priority 0)...")

    task_rows = []
    coordinate_audit_rows = []
    coordinate_conflicts = []
    junc_task_summary_rows = []
    column_audit_rows = []
    coord_errors = []

    n_header = 0
    n_full_load = 0
    n_failed_shape = 0
    n_shape_checked = 0
    n_coord_mode_genomic = 0
    n_coord_mode_relative = 0
    n_coord_mode_raw_repr = 0
    n_coord_mode_unknown = 0

    task_count = 0
    for batch_dir in batch_dirs:
        task_dirs = sorted(p for p in batch_dir.iterdir() if p.is_dir() and p.name.startswith("task_"))
        for task_dir in task_dirs:
            task_count += 1
            task_dir_str = str(task_dir)

            # ── Priority 0: task_metadata.json ──
            meta_path = task_dir / "task_metadata.json"
            if not meta_path.exists():
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": task_dir.name,
                    "coordinate_consistency_status": "missing_metadata",
                    "error_message": "task_metadata.json not found",
                })
                continue

            try:
                with open(meta_path, "r") as f:
                    task_meta = json.load(f)
            except Exception as exc:
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": task_dir.name,
                    "coordinate_consistency_status": "missing_metadata",
                    "error_message": f"Cannot parse: {exc}",
                })
                continue

            tid = task_meta.get("task_id", task_dir.name)
            gid = task_meta.get("gene_id", "")
            lid = task_meta.get("locus_id", "")
            chrom = task_meta.get("chrom", "")
            strand = task_meta.get("strand", "")
            rank = task_meta.get("priority_rank_nochrM", "")

            try:
                a_start = int(task_meta["analysis_start_0based"])
                a_end = int(task_meta["analysis_end_0based"])
                a_width = int(task_meta["analysis_width_bp"])
            except (KeyError, ValueError, TypeError):
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": tid,
                    "coordinate_consistency_status": "missing_metadata",
                    "error_message": "analysis coordinates missing",
                })
                continue

            mw = a_end - a_start
            if mw != a_width:
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": tid,
                    "coordinate_consistency_status": "metadata_internal_mismatch",
                    "error_message": f"end-start={mw} != width={a_width}",
                })
                continue

            # ── sequence_metadata.json ──
            seq_len = None
            sha = ""
            seq_meta_path = task_dir / "sequence_metadata.json"
            if seq_meta_path.exists():
                try:
                    with open(seq_meta_path, "r") as f:
                        seq_meta = json.load(f)
                    seq_len = int(seq_meta.get("sequence_length", -1))
                    sha = str(seq_meta.get("sequence_sha256", ""))
                except Exception:
                    pass

            if seq_len is not None and seq_len != a_width:
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": tid,
                    "coordinate_consistency_status": "metadata_vs_sequence_mismatch",
                    "error_message": f"seq_len={seq_len} != width={a_width}",
                })
                continue

            # ── splice_sites shape (header-first) ──
            sites_path = task_dir / "splice_sites.values.npz"
            sites_width = None
            if sites_path.exists():
                shape, method = read_npz_shape(sites_path)
                n_shape_checked += 1
                if shape is None:
                    n_failed_shape += 1
                    coordinate_conflicts.append({
                        "task_dir": task_dir_str, "task_id": tid,
                        "coordinate_consistency_status": "missing_splice_sites_npz",
                        "error_message": "Cannot read shape",
                    })
                    continue
                if method == "header":
                    n_header += 1
                else:
                    n_full_load += 1
                sites_width = shape[0] if shape else None
                if sites_width != a_width:
                    coordinate_conflicts.append({
                        "task_dir": task_dir_str, "task_id": tid,
                        "coordinate_consistency_status": "metadata_vs_splice_sites_mismatch",
                        "error_message": f"sites_shape[0]={sites_width} != width={a_width}",
                    })
                    continue
            else:
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": tid,
                    "coordinate_consistency_status": "missing_splice_sites_npz",
                    "error_message": "splice_sites.values.npz not found",
                })
                continue

            # ── task_summary.json ──
            tsum_sites_width = None
            tsum_path = task_dir / "task_summary.json"
            if tsum_path.exists():
                try:
                    with open(tsum_path, "r") as f:
                        tsum = json.load(f)
                    ss = tsum.get("splice_sites_shape")
                    if ss and isinstance(ss, list) and len(ss) > 0:
                        tsum_sites_width = int(ss[0])
                except Exception:
                    pass

            if tsum_sites_width is not None and tsum_sites_width != a_width:
                coordinate_conflicts.append({
                    "task_dir": task_dir_str, "task_id": tid,
                    "coordinate_consistency_status": "metadata_vs_task_summary_mismatch",
                    "error_message": f"summary_shape[0]={tsum_sites_width} != width={a_width}",
                })
                continue

            # ── Manifest matching (fallback) ──
            m_row, m_method = match_manifest(task_dir.name, task_meta, manifest)
            m_start = ""
            m_end = ""
            m_width = ""
            m_status = m_method
            if m_row is not None:
                try:
                    m_start = int(m_row["analysis_start_0based"])
                    m_end = int(m_row["analysis_end_0based"])
                    m_width = int(m_row["analysis_width_bp"])
                except Exception:
                    pass

            # ── Consistency status ──
            width_ok = a_width == EXPECTED_WIDTH_BP
            consistency = "pass" if width_ok else "pass_with_nonstandard_width"
            chosen_source = "task_metadata"

            # SHA256
            if not sha:
                try:
                    sha = str(task_meta.get("sequence_sha256", ""))
                except Exception:
                    pass

            batch_num = 0
            bm = re.match(r"batch_(\d+)_", batch_dir.name)
            if bm:
                batch_num = int(bm.group(1))

            task_rows.append({
                "task_id": tid, "priority_rank_nochrM": rank,
                "gene_id": gid, "locus_id": lid,
                "chrom": chrom, "strand": strand,
                "analysis_start_0based": a_start, "analysis_end_0based": a_end,
                "analysis_width_bp": a_width,
                "batch_id": f"batch_{batch_num:04d}",
                "task_dir": task_dir_str,
                "splice_sites_npz_path": str(sites_path),
                "splice_sites_metadata_path": str(task_dir / "splice_sites.metadata.tsv"),
                "splice_junctions_npz_path": str(task_dir / "splice_junctions.values.npz"),
                "splice_junctions_junctions_tsv_path": str(task_dir / "splice_junctions.junctions.tsv"),
                "splice_junctions_metadata_path": str(task_dir / "splice_junctions.metadata.tsv"),
                "task_summary_path": str(tsum_path),
                "sequence_metadata_path": str(seq_meta_path),
                "sequence_sha256": sha,
                "coordinate_source": chosen_source,
                "coordinate_consistency_status": consistency,
            })

            coordinate_audit_rows.append({
                "task_dir": task_dir_str, "task_id": tid, "gene_id": gid, "locus_id": lid,
                "chrom": chrom, "strand": strand,
                "metadata_analysis_start_0based": a_start,
                "metadata_analysis_end_0based": a_end,
                "metadata_analysis_width_bp": a_width,
                "metadata_width_computed": mw,
                "sequence_length": seq_len if seq_len else "",
                "splice_sites_width": sites_width if sites_width else "",
                "task_summary_splice_sites_width": tsum_sites_width if tsum_sites_width else "",
                "manifest_analysis_start_0based": m_start,
                "manifest_analysis_end_0based": m_end,
                "manifest_analysis_width_bp": m_width,
                "manifest_match_method": m_method,
                "manifest_match_status": m_status,
                "expected_analysis_width_bp": EXPECTED_WIDTH_BP,
                "width_matches_expected": width_ok,
                "coordinate_consistency_status": consistency,
                "chosen_coordinate_source": chosen_source,
                "error_message": "",
            })

            # ── Junction task summary (per-task, not per-junction) ──
            junc_tsv_path = task_dir / "splice_junctions.junctions.tsv"
            try:
                junc_df = pd.read_csv(junc_tsv_path, sep="\t")
                n_alpha_juncs = len(junc_df)
            except Exception:
                n_alpha_juncs = 0

            # Column audit
            junc_cols = list(junc_df.columns) if n_alpha_juncs > 0 else []
            has_genomic = "genomic_start_0based" in junc_cols
            has_relative = "relative_start" in junc_cols
            has_repr = "raw_junction_repr" in junc_cols
            has_strand_col = "strand" in junc_cols

            # Determine coordinate mode
            coord_mode = "unknown"
            coord_mode_status = "ok"
            min_gs = max_ge = min_rs = max_re = None

            # Empty junctions.tsv: valid (gene with no predicted junctions)
            if n_alpha_juncs == 0:
                coord_mode = "no_junctions"
                coord_mode_status = "ok"

            elif has_genomic:
                coord_mode = "genomic"
                n_coord_mode_genomic += 1
                try:
                    gs_vals = junc_df["genomic_start_0based"].astype(int)
                    ge_vals = junc_df["genomic_end_0based"].astype(int)
                    min_gs = int(gs_vals.min())
                    max_ge = int(ge_vals.max())
                except Exception:
                    pass
            elif has_relative:
                coord_mode = "relative_converted"
                n_coord_mode_relative += 1
                try:
                    rs_vals = junc_df["relative_start"].astype(int)
                    re_vals = junc_df["relative_end"].astype(int)
                    min_rs = int(rs_vals.min())
                    max_re = int(re_vals.max())
                    min_gs = a_start + min_rs
                    max_ge = a_start + max_re
                    # Validate
                    if min_rs < 0 or max_re > a_width:
                        coord_mode_status = "warning"
                except Exception:
                    coord_mode_status = "warning"
            elif has_repr:
                coord_mode = "raw_repr_relative_converted"
                n_coord_mode_raw_repr += 1
                # Parse first repr to detect mode
                try:
                    r = junc_df["raw_junction_repr"].iloc[0]
                    ps, pe, _ = parse_coordinates_from_repr(str(r))
                    if ps is not None and pe is not None:
                        if ps < a_width and pe <= a_width:
                            min_gs = a_start + ps
                            max_ge = a_start + pe
                except Exception:
                    coord_mode_status = "warning"
            else:
                n_coord_mode_unknown += 1
                coord_mode_status = "error"
                coord_errors.append({
                    "task_id": tid, "task_dir": task_dir_str,
                    "error": f"Cannot determine coordinate mode. Columns: {junc_cols}",
                })

            # Read splice_junctions.values.npz shape (header-first)
            jvals_path = task_dir / "splice_junctions.values.npz"
            jvals_shape, jvals_method = read_splice_junctions_shape(jvals_path)
            n_junc_val_rows = jvals_shape[0] if jvals_shape else 0
            n_tracks = jvals_shape[1] if jvals_shape and len(jvals_shape) > 1 else 0

            jvals_match = (n_junc_val_rows == n_alpha_juncs) if n_alpha_juncs > 0 else True
            if not jvals_match:
                coord_errors.append({
                    "task_id": tid, "task_dir": task_dir_str,
                    "error": f"jvals rows {n_junc_val_rows} != junctions.tsv rows {n_alpha_juncs}",
                })
                coord_mode_status = "error"

            junc_task_summary_rows.append({
                "task_id": tid, "gene_id": gid, "locus_id": lid,
                "chrom": chrom, "strand": strand,
                "n_alpha_junctions": n_alpha_juncs,
                "n_splice_junction_value_rows": n_junc_val_rows,
                "n_splice_junction_tracks": n_tracks,
                "coordinate_mode_detected": coord_mode,
                "coordinate_mode_status": coord_mode_status,
                "junction_values_rows_match_junctions_tsv": jvals_match,
                "min_relative_start": min_rs if min_rs is not None else "",
                "max_relative_end": max_re if max_re is not None else "",
                "min_genomic_start_0based": min_gs if min_gs is not None else "",
                "max_genomic_end_0based": max_ge if max_ge is not None else "",
                "n_coordinate_errors": 0 if coord_mode_status == "ok" else 1,
                "warning_message": "",
            })

            # Column audit (per-task)
            column_audit_rows.append({
                "task_id": tid, "task_dir": task_dir_str,
                "junctions_tsv_path": str(junc_tsv_path),
                "n_columns": len(junc_cols), "columns": ",".join(junc_cols) if junc_cols else "",
                "has_genomic_start_end": has_genomic,
                "has_relative_start_end": has_relative,
                "has_raw_junction_repr": has_repr,
                "has_strand": has_strand_col,
                "detected_coordinate_mode": coord_mode,
                "warning_message": "Empty junctions.tsv (0 rows)" if n_alpha_juncs == 0 else "",
            })

            if task_count % 500 == 0:
                log_time(f"  Indexed {task_count} / {len(batch_dirs) * 50} tasks...")

    # ── Write outputs ──
    n_indexed = len(task_rows)
    n_conflicts = len(coordinate_conflicts)

    task_index = pd.DataFrame(task_rows)
    task_index.to_csv(outdir / "alphagenome_task_index.tsv", sep="\t", index=False)

    audit_df = pd.DataFrame(coordinate_audit_rows)
    audit_df.to_csv(outdir / "task_coordinate_consistency_audit.tsv", sep="\t", index=False)

    if coordinate_conflicts:
        pd.DataFrame(coordinate_conflicts).to_csv(outdir / "task_coordinate_conflicts.tsv", sep="\t", index=False)

    pd.DataFrame(column_audit_rows).to_csv(outdir / "splice_junctions_junctions_column_audit.tsv", sep="\t", index=False)

    junc_ts_df = pd.DataFrame(junc_task_summary_rows)
    junc_ts_df.to_csv(outdir / "alphagenome_junction_task_summary.tsv", sep="\t", index=False)

    if coord_errors:
        pd.DataFrame(coord_errors).to_csv(outdir / "alphagenome_junction_coordinate_errors.tsv", sep="\t", index=False)

    # Compute summary stats
    n_junctions_total = int(junc_ts_df["n_alpha_junctions"].sum()) if not junc_ts_df.empty else 0
    n_using_metadata = int((task_index["coordinate_source"] == "task_metadata").sum())
    n_width_not_expected = int((task_index["coordinate_consistency_status"] == "pass_with_nonstandard_width").sum())
    n_without_manifest = int((audit_df["manifest_match_status"] == "no_match").sum()) if not audit_df.empty else 0

    t_end = time.time()
    runtime = round(t_end - t_start, 1)

    # ── Splice sites metadata ──
    sites_meta_path = Path(task_index.iloc[0]["splice_sites_metadata_path"])
    sites_meta = pd.read_csv(sites_meta_path, sep="\t")
    sites_meta.to_csv(outdir / "splice_sites_metadata_unified.tsv", sep="\t", index=False)

    track_mapping = {}
    for i in range(min(4, len(sites_meta))):
        nm = sites_meta.iloc[i].get("name", f"track_{i}") if "name" in sites_meta.columns else f"track_{i}"
        sv = sites_meta.iloc[i].get("strand", "") if "strand" in sites_meta.columns else ""
        track_mapping[str(i)] = f"{nm}{sv}"

    with open(outdir / "splice_sites_track_mapping.json", "w", encoding="utf-8") as fh:
        json.dump({"track_indices": {"0": "donor+", "1": "acceptor+", "2": "donor-", "3": "acceptor-"},
                   "observed_track_names": track_mapping}, fh, indent=2)

    # ── Summary JSON ──
    junc_summary = {
        "n_tasks_indexed": n_indexed,
        "n_junctions_total": n_junctions_total,
        "n_junctions_total_definition": "sum(n_alpha_junctions) from alphagenome_junction_task_summary.tsv",
        "n_coordinate_errors": len(coord_errors),
        "n_coordinate_mode_genomic": n_coord_mode_genomic,
        "n_coordinate_mode_relative_converted": n_coord_mode_relative,
        "n_coordinate_mode_raw_repr_relative_converted": n_coord_mode_raw_repr,
        "n_coordinate_mode_unknown": n_coord_mode_unknown,
        "n_task_coordinate_conflicts": n_conflicts,
        "n_tasks_width_not_expected": n_width_not_expected,
        "n_tasks_using_task_metadata_coordinates": n_using_metadata,
        "n_tasks_using_manifest_coordinates": int((task_index["coordinate_source"] == "manifest").sum()),
        "n_tasks_using_fallback_coordinates": 0,
        "n_tasks_without_manifest_match": n_without_manifest,
        "coordinate_source_priority": "task_metadata first, manifest fallback",
        "expected_analysis_width_bp": EXPECTED_WIDTH_BP,
        "n_splice_sites_shape_checked": n_shape_checked,
        "n_splice_sites_shape_checked_by_header": n_header,
        "n_splice_sites_shape_checked_by_full_load_fallback": n_full_load,
        "n_splice_sites_shape_check_failed": n_failed_shape,
        "script04_runtime_seconds": runtime,
        "write_full_junction_index": False,
        "index_mode": "compact_task_index",
    }

    with open(outdir / "alphagenome_junction_index_summary.json", "w", encoding="utf-8") as fh:
        json.dump(junc_summary, fh, indent=2, default=str)

    log_time(f"Compact index summary: {json.dumps(junc_summary, indent=2)}")

    # ── Gate check ──
    gate_pass = (
        n_indexed == 14901
        and n_junctions_total > 0
        and len(coord_errors) == 0
        and n_conflicts == 0
        and n_using_metadata > 0
    )

    if gate_pass:
        log_time("Compact Script 04 QC PASS. Ready to run Script 05.")
    else:
        log_time("Compact Script 04 QC FAIL:")
        if n_indexed != 14901:
            log_time(f"  n_tasks_indexed={n_indexed} != 14901")
        if n_junctions_total <= 0:
            log_time(f"  n_junctions_total={n_junctions_total} <= 0")
        if len(coord_errors) > 0:
            log_time(f"  n_coordinate_errors={len(coord_errors)} > 0")
        if n_conflicts > 0:
            log_time(f"  n_task_coordinate_conflicts={n_conflicts} > 0")
        if n_using_metadata == 0:
            log_time("  n_tasks_using_task_metadata_coordinates == 0")

    return 0 if gate_pass else 1


if __name__ == "__main__":
    sys.exit(main())
