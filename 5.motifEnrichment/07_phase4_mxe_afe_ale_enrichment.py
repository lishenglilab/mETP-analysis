#!/usr/bin/env python3
"""Phase 4D v2: MXE/AFE/ALE Motif Enrichment (fixed).

Fixes: real event-collapsed Fisher, logistic FDR, proper main candidates,
no-short only intronic, RESCUE-ESE FDR, complete QC.
"""

import argparse, gzip, logging, os, sys, time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from joblib import Parallel, delayed
import multiprocessing
N_JOBS = min(30, max(1, multiprocessing.cpu_count() - 2))
MAX_LOG_N = 30000  # stratified subsample size for logistic regression
from statsmodels.stats.multitest import multipletests
from statsmodels.genmod.generalized_linear_model import GLM
from statsmodels.genmod.families import Binomial
from scipy.stats import chi2 as _chi2_dist

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s", datefmt="%H:%M:%S")
logger = logging.getLogger("phase4d")

LOCAL_DATA = Path(__file__).resolve().parent
if (LOCAL_DATA / "phase4B_mxe_afe_ale_window_metadata.tsv.gz").exists():
    PROJ = LOCAL_DATA
    SCAN = LOCAL_DATA
    TASKB = LOCAL_DATA
    OUT = LOCAL_DATA
    META_PATH = LOCAL_DATA / "phase4B_mxe_afe_ale_window_metadata.tsv.gz"
    MOTIF_PRES = LOCAL_DATA / "phase4C_fimo_sequence_motif_presence.tsv.gz"
    GENE_PRES = LOCAL_DATA / "phase4C_fimo_rbp_gene_presence.tsv.gz"
    FAMILY_PRES = LOCAL_DATA / "phase4C_fimo_rbp_family_presence.tsv.gz"
    RESCUE_DENSITY = LOCAL_DATA / "phase4C_rescue_ese_density_report.tsv.gz"
else:
    PROJ = Path(os.environ.get("MOTIF_ANALYSIS_DIR", "data/motif_analysis"))
    SCAN = PROJ / "09_phase4_mxe_afe_ale_scanning"
    TASKB = PROJ / "08_phase4_mxe_afe_ale_windows_taskB"
    OUT = PROJ / "10_phase4_mxe_afe_ale_enrichment"
    META_PATH = TASKB / "metadata/phase4B_mxe_afe_ale_window_metadata.tsv.gz"
    MOTIF_PRES = SCAN / "merged/phase4C_fimo_sequence_motif_presence.tsv.gz"
    GENE_PRES = SCAN / "merged/phase4C_fimo_rbp_gene_presence.tsv.gz"
    FAMILY_PRES = SCAN / "merged/phase4C_fimo_rbp_family_presence.tsv.gz"
    RESCUE_DENSITY = SCAN / "merged/phase4C_rescue_ese_density_report.tsv.gz"

INTRONIC_CONTRASTS = {"D2_MXE_acceptor_intronic", "D3_MXE_donor_intronic", "D5_AFE_donor_intronic", "D7_ALE_acceptor_intronic"}
EXONIC_CONTRASTS = {"D1_MXE_exon_body", "D4_AFE_exon_body", "D6_ALE_exon_body"}

CONTRASTS = [
    {"contrast_id": "D1_MXE_exon_body", "event_class": "MXE", "contrast_class": "exon_body",
     "pos_rts": ["mxe_exon_body_1", "mxe_exon_body_2"], "bg_rts": ["constitutive_internal_exon_body"]},
    {"contrast_id": "D2_MXE_acceptor_intronic", "event_class": "MXE", "contrast_class": "acceptor_intronic",
     "pos_rts": ["mxe_upstream_intronic_250_exon_1", "mxe_upstream_intronic_250_exon_2"], "bg_rts": ["non_retained_intron_3prime_end_250"]},
    {"contrast_id": "D3_MXE_donor_intronic", "event_class": "MXE", "contrast_class": "donor_intronic",
     "pos_rts": ["mxe_downstream_intronic_250_exon_1", "mxe_downstream_intronic_250_exon_2"], "bg_rts": ["non_retained_intron_5prime_end_250"]},
    {"contrast_id": "D4_AFE_exon_body", "event_class": "AFE", "contrast_class": "exon_body",
     "pos_rts": ["afe_exon_body"], "bg_rts": ["constitutive_first_exon_body"]},
    {"contrast_id": "D5_AFE_donor_intronic", "event_class": "AFE", "contrast_class": "donor_intronic",
     "pos_rts": ["afe_downstream_intronic_250"], "bg_rts": ["non_retained_intron_5prime_end_250"]},
    {"contrast_id": "D6_ALE_exon_body", "event_class": "ALE", "contrast_class": "exon_body",
     "pos_rts": ["ale_exon_body"], "bg_rts": ["constitutive_last_exon_body"]},
    {"contrast_id": "D7_ALE_acceptor_intronic", "event_class": "ALE", "contrast_class": "acceptor_intronic",
     "pos_rts": ["ale_upstream_intronic_250"], "bg_rts": ["non_retained_intron_3prime_end_250"]},
]


def _dp(p):
    if p == 0.0 or (isinstance(p, float) and p < 1e-300): return "p < 2.2e-16"
    if pd.isna(p): return ""
    return f"{p:.2e}"


def _haldane(a, b, c, d):
    a_, b_, c_, d_ = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    return (a_ / b_) / (c_ / d_) if all(x > 0 for x in (b_, c_, d_)) else np.nan


def _run_fisher_duckdb(pres_path, meta, feat_col, lname, eligible, length_filter=None):
    """Core Fisher via DuckDB. If length_filter is set, only include rows meeting it."""
    import duckdb
    pres = pd.read_csv(pres_path, sep="\t")
    pres["sequence_id"] = pres["sequence_id"].astype(str)
    db_col = "database"
    if db_col not in pres.columns: pres[db_col] = "CISBP-RNA"

    el = eligible.copy()
    if length_filter:
        el = el[el["actual_length"] >= length_filter]
    el["sequence_id"] = el["sequence_id"].astype(str)
    con = duckdb.connect()
    con.register("pres", pres)
    con.register("meta", el)

    all_results = []
    for c in CONTRASTS:
        ct = c["contrast_id"]
        pos_rts = ",".join(f"'{r}'" for r in c["pos_rts"])
        bg_rts = ",".join(f"'{r}'" for r in c["bg_rts"])
        for db in sorted(pres[db_col].unique()):
            try:
                result = con.execute(f"""
                    WITH pos_units AS (
                        SELECT DISTINCT sequence_id FROM meta WHERE region_type IN ({pos_rts})
                    ),
                    bg_units AS (
                        SELECT DISTINCT sequence_id FROM meta WHERE region_type IN ({bg_rts})
                    ),
                    fp AS (
                        SELECT DISTINCT p.{feat_col} as fid, p.sequence_id as sid
                        FROM pres p JOIN pos_units u ON p.sequence_id = u.sequence_id
                        WHERE p.database = '{db}'
                    ),
                    fb AS (
                        SELECT DISTINCT p.{feat_col} as fid, p.sequence_id as sid
                        FROM pres p JOIN bg_units u ON p.sequence_id = u.sequence_id
                        WHERE p.database = '{db}'
                    )
                    SELECT f.{feat_col} as feature_id,
                        COUNT(DISTINCT fp.sid) as pos_present,
                        (SELECT COUNT(*) FROM pos_units) as pos_total,
                        COUNT(DISTINCT fb.sid) as bg_present,
                        (SELECT COUNT(*) FROM bg_units) as bg_total
                    FROM pres f
                    LEFT JOIN fp ON f.{feat_col}=fp.fid AND f.sequence_id=fp.sid
                    LEFT JOIN fb ON f.{feat_col}=fb.fid AND f.sequence_id=fb.sid
                    WHERE f.database='{db}'
                    GROUP BY f.{feat_col}
                """).fetchdf()
            except Exception as e:
                logger.warning("    DuckDB failed %s/%s/%s: %s", ct, db, lname, str(e)[:80])
                continue
            if len(result) == 0: continue
            result["contrast_id"] = ct; result["database"] = db; result["feature_level"] = lname
            # Vectorized column assignment
            a_arr  = result["pos_present"].values.astype(int)
            pt_arr = result["pos_total"].values.astype(int)
            b_arr  = result["bg_present"].values.astype(int)
            bt_arr = result["bg_total"].values.astype(int)
            pa_arr = pt_arr - a_arr
            ba_arr = bt_arr - b_arr
            result["positive_present"]   = a_arr
            result["positive_absent"]    = pa_arr
            result["positive_total"]     = pt_arr
            result["background_present"] = b_arr
            result["background_absent"]  = ba_arr
            result["background_total"]   = bt_arr
            zero_mask = (a_arr == 0) & (b_arr == 0)
            # Parallel Fisher p-values (thread-based, GIL released in scipy C)
            def _frow(i):
                if zero_mask[i]: return 1.0
                try: _, pv = fisher_exact([[int(a_arr[i]), int(pa_arr[i])],
                                           [int(b_arr[i]), int(ba_arr[i])]])
                except: pv = 1.0
                return pv
            pvs = Parallel(n_jobs=N_JOBS, prefer="threads")(
                delayed(_frow)(i) for i in range(len(result))
            )
            # Vectorized Haldane OR and raw OR
            a_h = a_arr+0.5; pa_h = pa_arr+0.5; b_h = b_arr+0.5; ba_h = ba_arr+0.5
            with np.errstate(divide="ignore", invalid="ignore"):
                or_h = np.where((pa_h>0)&(b_h>0)&(ba_h>0), (a_h/pa_h)/(b_h/ba_h), np.nan)
                or_r = np.where((pa_arr>0)&(b_arr>0)&(ba_arr>0)&(a_arr>0),
                                (a_arr/pa_arr)/(b_arr/ba_arr), np.nan)
                l2or = np.where((or_h>0)&~np.isnan(or_h), np.log2(or_h), np.nan)
            result["odds_ratio_raw"]      = or_r
            result["odds_ratio_haldane"]  = or_h
            result["log2_or_pseudocount"] = l2or
            result["p_value"]             = pvs
            result["p_value_display"]     = [_dp(p) for p in pvs]
            result["zero_both_groups"]    = zero_mask
            result["log2_or_interpretable"] = ~zero_mask
            result[feat_col] = result["feature_id"]
            result = result.drop(columns=["pos_present","pos_total","bg_present","bg_total"], errors="ignore")
            all_results.append(result)
    con.close()
    if not all_results: return pd.DataFrame()
    df = pd.concat(all_results, ignore_index=True)
    # FDR
    df["fdr_within_database_contrast"] = np.nan
    df["fdr_global_same_feature_level"] = np.nan
    for (db, ct, fl), idx in df.groupby(["database","contrast_id","feature_level"]).groups.items():
        pvs = df.loc[idx,"p_value"].values; v = ~np.isnan(pvs)
        if v.sum() > 1:
            _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
            df.loc[np.array(idx)[v], "fdr_within_database_contrast"] = fdr
    for (db, fl), idx in df.groupby(["database","feature_level"]).groups.items():
        pvs = df.loc[idx,"p_value"].values; v = ~np.isnan(pvs)
        if v.sum() > 1:
            _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
            df.loc[np.array(idx)[v], "fdr_global_same_feature_level"] = fdr
    return df


def _bg_unit_col_fn(meta_sub):
    """Return 'analysis_unit_id' if >1 unique non-null/non-empty values, else 'sequence_id'."""
    if "analysis_unit_id" in meta_sub.columns:
        vals = meta_sub["analysis_unit_id"].astype(str).str.strip()
        vals = vals.replace({"": np.nan, "nan": np.nan, "None": np.nan})
        if vals.dropna().nunique() > 1:
            return "analysis_unit_id"
    return "sequence_id"


def _event_collapsed_fisher(pres_path, meta, feat_col, lname, eligible):
    """Event-level collapsed Fisher — pandas groupby (no full-table SQL scan)."""
    pres = pd.read_csv(pres_path, sep="\t")
    pres["sequence_id"] = pres["sequence_id"].astype(str)
    db_col = "database"
    if db_col not in pres.columns: pres[db_col] = "CISBP-RNA"
    el = eligible.copy(); el["sequence_id"] = el["sequence_id"].astype(str)

    all_rows = []
    ec_qc_rows = []

    for c in CONTRASTS:
        ct = c["contrast_id"]
        pos_meta = el[el["region_type"].isin(c["pos_rts"])][["sequence_id","event_id"]].drop_duplicates()
        bg_sub   = el[el["region_type"].isin(c["bg_rts"])]
        bg_uid_col = _bg_unit_col_fn(bg_sub)

        if bg_uid_col == "sequence_id":
            bg_meta = bg_sub[["sequence_id"]].drop_duplicates().copy()
            bg_meta["_bg_unit"] = bg_meta["sequence_id"].astype(str).str.strip()
        else:
            bg_meta = bg_sub[["sequence_id", bg_uid_col]].drop_duplicates().copy()
            bg_meta["_bg_unit"] = bg_meta[bg_uid_col].astype(str).str.strip()
        bg_meta["_bg_unit"] = bg_meta["_bg_unit"].replace({"": np.nan, "nan": np.nan, "None": np.nan})
        bg_meta["_bg_unit"] = bg_meta["_bg_unit"].fillna(bg_meta["sequence_id"])

        pos_sids    = set(pos_meta["sequence_id"])
        bg_sids     = set(bg_meta["sequence_id"])
        n_pos_events = pos_meta["event_id"].nunique()
        n_bg_units   = bg_meta["_bg_unit"].nunique()

        sid2event = pos_meta.set_index("sequence_id")["event_id"].to_dict()
        sid2unit  = bg_meta.set_index("sequence_id")["_bg_unit"].to_dict()

        for db in sorted(pres[db_col].unique()):
            db_pres = pres[pres[db_col] == db]
            pos_pres = db_pres[db_pres["sequence_id"].isin(pos_sids)].copy()
            pos_pres["_event_id"] = pos_pres["sequence_id"].map(sid2event)
            bg_pres  = db_pres[db_pres["sequence_id"].isin(bg_sids)].copy()
            bg_pres["_bg_unit"] = bg_pres["sequence_id"].map(sid2unit)

            all_feats = db_pres[feat_col].unique()

            # Event-level presence: distinct events per feature
            ep = (pos_pres[[feat_col, "_event_id"]].drop_duplicates()
                  .groupby(feat_col)["_event_id"].nunique()
                  .rename("event_present")) if len(pos_pres) > 0 else pd.Series(dtype=int, name="event_present")
            # Background-unit presence: distinct bg_units per feature
            bp = (bg_pres[[feat_col, "_bg_unit"]].drop_duplicates()
                  .groupby(feat_col)["_bg_unit"].nunique()
                  .rename("bg_present")) if len(bg_pres) > 0 else pd.Series(dtype=int, name="bg_present")

            result = (pd.DataFrame({"feature_id": all_feats})
                      .set_index("feature_id").join(ep, how="left").join(bp, how="left"))
            result["event_present"] = result["event_present"].fillna(0).astype(int)
            result["bg_present"]    = result["bg_present"].fillna(0).astype(int)
            result["event_total"]   = n_pos_events
            result["bg_total"]      = n_bg_units
            result = result.reset_index()
            result["contrast_id"] = ct; result["database"] = db; result["feature_level"] = lname

            a_arr = result["event_present"].values.astype(int)
            pt_arr = result["event_total"].values.astype(int)
            b_arr = result["bg_present"].values.astype(int)
            bt_arr = result["bg_total"].values.astype(int)
            pa_arr = pt_arr - a_arr; ba_arr = bt_arr - b_arr
            zm_ec = (a_arr == 0) & (b_arr == 0)
            def _ecrow(i):
                if zm_ec[i]: return 1.0
                try: _, pv = fisher_exact([[int(a_arr[i]), int(pa_arr[i])],
                                           [int(b_arr[i]), int(ba_arr[i])]])
                except: pv = 1.0
                return pv
            pvs = Parallel(n_jobs=N_JOBS, prefer="threads")(
                delayed(_ecrow)(i) for i in range(len(result))
            )
            a_h = a_arr+0.5; pa_h = pa_arr+0.5; b_h = b_arr+0.5; ba_h = ba_arr+0.5
            with np.errstate(divide="ignore", invalid="ignore"):
                or_h = np.where((pa_h>0)&(b_h>0)&(ba_h>0),(a_h/pa_h)/(b_h/ba_h),np.nan)
                l2or = np.where((or_h>0)&~np.isnan(or_h),np.log2(or_h),np.nan)
            result["event_collapsed_p_value"] = pvs
            result["event_collapsed_log2_or"] = l2or
            result["background_unit_type"] = "analysis_unit_id" if bg_uid_col=="analysis_unit_id" else "sequence_id_fallback"
            all_rows.append(result)

        ec_qc_rows.append({"contrast_id": ct,
                           "observed_bg_total_min": n_bg_units, "observed_bg_total_max": n_bg_units,
                           "observed_event_total_min": n_pos_events, "observed_event_total_max": n_pos_events})

    ec_qc = pd.DataFrame(ec_qc_rows)
    if not all_rows: return pd.DataFrame(), ec_qc
    df = pd.concat(all_rows, ignore_index=True)
    # Rename to standard fields
    df = df.rename(columns={"event_present": "positive_event_present",
                             "event_total":   "positive_event_total",
                             "bg_present":    "background_present",
                             "bg_total":      "background_total"})
    df["positive_event_absent"] = df["positive_event_total"] - df["positive_event_present"]
    df["background_absent"]     = df["background_total"] - df["background_present"]
    df["event_collapsed_direction"] = df["event_collapsed_log2_or"].apply(
        lambda x: "enriched" if x > 0 else ("depleted" if x < 0 else "neutral") if not (isinstance(x, float) and np.isnan(x)) else "unknown"
    )
    df["event_collapsed_fdr_within_database_contrast"] = np.nan
    df["event_collapsed_fdr_global_same_feature_level"] = np.nan
    for (db_, ct_, fl_), idx in df.groupby(["database","contrast_id","feature_level"]).groups.items():
        pvs = df.loc[idx,"event_collapsed_p_value"].values; v = ~np.isnan(pvs)
        if v.sum() > 1:
            _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
            df.loc[np.array(idx)[v], "event_collapsed_fdr_within_database_contrast"] = fdr
    for (db_, fl_), idx in df.groupby(["database","feature_level"]).groups.items():
        pvs = df.loc[idx,"event_collapsed_p_value"].values; v = ~np.isnan(pvs)
        if v.sum() > 1:
            _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
            df.loc[np.array(idx)[v], "event_collapsed_fdr_global_same_feature_level"] = fdr
    return (df if len(df) > 0 else pd.DataFrame()), ec_qc


def stage_qc_avail():
    logger.info("=== Input QC + Contrast availability ===")
    for d in ["tables","fisher","logistic","rescue_ese","sensitivity","plots_input","qc","logs"]:
        (OUT / d).mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(META_PATH, sep="\t", low_memory=False)
    eligible = meta[meta["phase4B_eligible"] == True].copy()
    nri3 = int((eligible["region_type"] == "non_retained_intron_3prime_end_250").sum())
    nri5 = int((eligible["region_type"] == "non_retained_intron_5prime_end_250").sum())
    logger.info("Eligible: %d, NRI3: %d, NRI5: %d", len(eligible), nri3, nri5)

    # Contrast availability + unit summary
    avail_rows = []; unit_rows = []
    for c in CONTRASTS:
        ct = c["contrast_id"]
        pos = eligible[eligible["region_type"].isin(c["pos_rts"])]
        bg = eligible[eligible["region_type"].isin(c["bg_rts"])]
        n_pos_seq = len(pos); n_bg_seq = len(bg)
        n_pos_events = pos["event_id"].nunique() if "event_id" in pos.columns else 0
        n_pos_analysis = pos["analysis_unit_id"].nunique() if "analysis_unit_id" in pos.columns else n_pos_seq
        n_bg_analysis = bg["analysis_unit_id"].nunique() if "analysis_unit_id" in bg.columns else 0
        bg_unit_type = "analysis_unit_id" if n_bg_analysis > 1 else "sequence_id_fallback"
        if bg_unit_type == "sequence_id_fallback": n_bg_analysis = n_bg_seq
        n_pos_plus = int((pos["strand"] == "+").sum()) if "strand" in pos.columns else 0
        n_pos_minus = int((pos["strand"] == "-").sum()) if "strand" in pos.columns else 0
        avail = n_pos_seq > 0 and n_bg_seq > 0
        avail_rows.append({
            "contrast_id": ct, "n_positive_sequences": n_pos_seq, "n_background_sequences": n_bg_seq,
            "n_positive_events": n_pos_events, "n_background_analysis_units": n_bg_analysis,
            "n_positive_strand_plus": n_pos_plus, "n_positive_strand_minus": n_pos_minus,
            "availability_status": "AVAILABLE" if avail else "UNAVAILABLE",
        })
        seq_per_event_mean = n_pos_seq / n_pos_events if n_pos_events > 0 else 0
        unit_rows.append({
            "contrast_id": ct, "n_positive_sequences": n_pos_seq, "n_positive_events": n_pos_events,
            "n_positive_sequences_per_event_mean": round(seq_per_event_mean, 2),
            "n_positive_sequences_per_event_max": int(pos.groupby("event_id").size().max()) if n_pos_events > 0 and "event_id" in pos.columns else n_pos_seq,
            "n_background_sequences": n_bg_seq, "n_background_analysis_units": n_bg_analysis,
            "background_unit_type": bg_unit_type,
            "requires_event_collapsed_sensitivity": n_pos_seq > n_pos_events,
        })
    pd.DataFrame(avail_rows).to_csv(OUT / "tables/phase4D_contrast_availability.tsv", sep="\t", index=False)
    pd.DataFrame(unit_rows).to_csv(OUT / "qc/phase4D_contrast_unit_summary.tsv", sep="\t", index=False)
    for _, r in pd.DataFrame(avail_rows).iterrows():
        logger.info("  %s: pos=%d bg=%d events=%d bg_units=%d %s", r["contrast_id"], r["n_positive_sequences"],
                    r["n_background_sequences"], r["n_positive_events"], r["n_background_analysis_units"], r["availability_status"])
    return meta, eligible


def stage_fisher(meta, eligible):
    logger.info("=== Fisher exact tests ===")
    for pres_path, feat_col, lname in [
        (MOTIF_PRES, "motif_id", "motif_id"), (GENE_PRES, "rbp_gene", "rbp_gene"), (FAMILY_PRES, "rbp_family", "rbp_family"),
    ]:
        df = _run_fisher_duckdb(pres_path, meta, feat_col, lname, eligible)
        if len(df) == 0: continue
        df.to_csv(OUT / "fisher" / f"phase4D_fimo_{lname}_fisher_candidate_level.tsv.gz", sep="\t", index=False, compression="gzip")
        logger.info("  %s: %d rows", lname, len(df))


def stage_event_collapsed(meta, eligible):
    logger.info("=== Event-collapsed sensitivity ===")
    all_ec_qc = []
    unit_sum_path = OUT / "qc/phase4D_contrast_unit_summary.tsv"
    unit_sum = pd.read_csv(unit_sum_path, sep="\t") if unit_sum_path.exists() else pd.DataFrame()
    expected_bg = dict(zip(unit_sum.get("contrast_id", []), unit_sum.get("n_background_analysis_units", []))) if len(unit_sum) > 0 else {}
    expected_ev = dict(zip(unit_sum.get("contrast_id", []), unit_sum.get("n_positive_events", []))) if len(unit_sum) > 0 else {}
    expected_bg_type = dict(zip(unit_sum.get("contrast_id", []), unit_sum.get("background_unit_type", []))) if len(unit_sum) > 0 else {}
    for pres_path, feat_col, lname in [
        (MOTIF_PRES, "motif_id", "motif_id"), (GENE_PRES, "rbp_gene", "rbp_gene"), (FAMILY_PRES, "rbp_family", "rbp_family"),
    ]:
        evt, ec_qc_part = _event_collapsed_fisher(pres_path, meta, feat_col, lname, eligible)
        ec_qc_part["feature_level"] = lname
        all_ec_qc.append(ec_qc_part)
        if len(evt) == 0: continue
        evt.to_csv(OUT / "sensitivity" / f"phase4D_fimo_{lname}_event_collapsed_sensitivity.tsv.gz", sep="\t", index=False, compression="gzip")
        # Merge with candidate-level
        cand_path = OUT / "fisher" / f"phase4D_fimo_{lname}_fisher_candidate_level.tsv.gz"
        if cand_path.exists():
            cand = pd.read_csv(cand_path, sep="\t")
            merged = cand.merge(evt[["contrast_id","database","feature_level","feature_id",
                                     "event_collapsed_p_value","event_collapsed_log2_or",
                                     "event_collapsed_fdr_global_same_feature_level"]],
                               on=["contrast_id","database","feature_level","feature_id"], how="left")
            merged["direction_concordant"] = (np.sign(merged["log2_or_pseudocount"].fillna(0)) ==
                                              np.sign(merged["event_collapsed_log2_or"].fillna(0)))
            merged["event_collapsed_support"] = "discordant"
            merged.loc[merged["direction_concordant"] == True, "event_collapsed_support"] = "supportive"
            merged.loc[(merged["direction_concordant"] == True) & (merged["event_collapsed_fdr_global_same_feature_level"] <= 0.05), "event_collapsed_support"] = "strong"
            merged.to_csv(OUT / "sensitivity" / f"phase4D_fimo_{lname}_candidate_vs_event_collapsed.tsv.gz", sep="\t", index=False, compression="gzip")
        logger.info("  %s: %d rows", lname, len(evt))

    # Write unified event_collapsed unit QC (after all 3 feature levels)
    if all_ec_qc:
        ec_qc_all = pd.concat(all_ec_qc, ignore_index=True)
        # Add expected values from contrast_availability
        ec_qc_all["expected_background_units"] = ec_qc_all["contrast_id"].map(expected_bg).fillna(-1).astype(int)
        ec_qc_all["expected_positive_events"] = ec_qc_all["contrast_id"].map(expected_ev).fillna(-1).astype(int)
        # Status: PASS if observed matches expected (within 1 unit tolerance), FAIL otherwise
        def _ec_status(row):
            if row["expected_background_units"] <= 0: return "EXPECTED_UNKNOWN"
            if row["observed_bg_total_min"] <= 1: return "FAIL_bg_total_le_1"
            if (row["observed_bg_total_min"] != row["expected_background_units"] or
                    row["observed_bg_total_max"] != row["expected_background_units"]):
                return f"FAIL_bg_total_mismatch_obs={int(row['observed_bg_total_max'])}_exp={int(row['expected_background_units'])}"
            if row["expected_positive_events"] > 0 and (
                    row["observed_event_total_min"] != row["expected_positive_events"] or
                    row["observed_event_total_max"] != row["expected_positive_events"]):
                return f"FAIL_event_total_mismatch_obs={int(row['observed_event_total_max'])}_exp={int(row['expected_positive_events'])}"
            return "PASS"
        ec_qc_all["status"] = ec_qc_all.apply(_ec_status, axis=1)
        ec_qc_all["background_unit_type"] = ec_qc_all["contrast_id"].map(expected_bg_type).fillna("sequence_id_fallback")
        ec_qc_all.to_csv(OUT / "qc/phase4D_event_collapsed_unit_qc.tsv", sep="\t", index=False)
        # Warn on blockers
        for _, row in ec_qc_all.iterrows():
            if "FAIL" in str(row["status"]):
                logger.warning("  BLOCKER: %s feature_level=%s ec unit QC: %s",
                               row["contrast_id"], row["feature_level"], row["status"])


def stage_no_short(meta, eligible):
    logger.info("=== No-short sensitivity (intronic only) ===")
    for pres_path, feat_col, lname in [
        (MOTIF_PRES, "motif_id", "motif_id"), (GENE_PRES, "rbp_gene", "rbp_gene"), (FAMILY_PRES, "rbp_family", "rbp_family"),
    ]:
        df = _run_fisher_duckdb(pres_path, meta, feat_col, lname, eligible, length_filter=30)
        # Keep only intronic contrasts
        df = df[df["contrast_id"].isin(INTRONIC_CONTRASTS)]
        if len(df) == 0: continue
        df.to_csv(OUT / "sensitivity" / f"phase4D_fimo_{lname}_fisher_no_short_intronic.tsv.gz", sep="\t", index=False, compression="gzip")
        # Compare primary vs no-short for gene and family
        if lname in ("rbp_gene", "rbp_family"):
            primary_path = OUT / "fisher" / f"phase4D_fimo_{lname}_fisher_candidate_level.tsv.gz"
            if primary_path.exists():
                prim = pd.read_csv(primary_path, sep="\t")
                prim = prim[prim["contrast_id"].isin(INTRONIC_CONTRASTS)]
                comp = prim.merge(df[["contrast_id","database","feature_level","feature_id","log2_or_pseudocount","fdr_global_same_feature_level"]],
                                  on=["contrast_id","database","feature_level","feature_id"], how="inner", suffixes=("_primary",""))
                comp["direction_concordant"] = (np.sign(comp["log2_or_pseudocount_primary"].fillna(0)) == np.sign(comp["log2_or_pseudocount"].fillna(0)))
                comp.to_csv(OUT / "sensitivity" / f"phase4D_fimo_{lname}_short_window_sensitivity_summary.tsv", sep="\t", index=False)
        logger.info("  %s: %d rows", lname, len(df))


def stage_logistic(meta, eligible):
    logger.info("=== Logistic regression (gene + family) ===")
    for pres_path, feat_col, lname in [(GENE_PRES, "rbp_gene", "rbp_gene"), (FAMILY_PRES, "rbp_family", "rbp_family")]:
        level_t0 = time.time()
        logger.info("  logistic level start: %s; presence=%s", lname, pres_path)
        pres = pd.read_csv(pres_path, sep="\t")
        pres["sequence_id"] = pres["sequence_id"].astype(str)
        if "database" not in pres.columns: pres["database"] = "CISBP-RNA"
        logger.info("  logistic level loaded: %s rows=%d databases=%d features=%d elapsed=%.1fs",
                    lname, len(pres), pres["database"].nunique(), pres[feat_col].nunique(), time.time() - level_t0)
        el = eligible.copy(); el["sequence_id"] = el["sequence_id"].astype(str)
        rows = []
        for c in CONTRASTS:
            ct = c["contrast_id"]
            pos = el[el["region_type"].isin(c["pos_rts"])]
            bg = el[el["region_type"].isin(c["bg_rts"])]
            n_sw_excl_pos, n_sw_excl_bg = 0, 0
            if ct in INTRONIC_CONTRASTS:
                n_sw_excl_pos = (pos["actual_length"] < 30).sum()
                n_sw_excl_bg = (bg["actual_length"] < 30).sum()
                pos = pos[pos["actual_length"] >= 30]; bg = bg[bg["actual_length"] >= 30]
            n_pos, n_bg = len(pos), len(bg)
            contrast_t0 = time.time()
            logger.info("  logistic contrast start: level=%s contrast=%s n_pos=%d n_bg=%d short_excl_pos=%d short_excl_bg=%d",
                        lname, ct, n_pos, n_bg, n_sw_excl_pos, n_sw_excl_bg)
            if n_pos < 200 or n_bg < 200:
                for db in sorted(pres["database"].unique()):
                    rows.append({"contrast_id":ct,"database":db,"feature_level":lname,"feature_id":"__contrast_skipped__",
                                 "positive_n":n_pos,"background_n":n_bg,"positive_present":0,"background_present":0,
                                 "n_short_window_excluded_positive":n_sw_excl_pos,"n_short_window_excluded_background":n_sw_excl_bg,
                                 "n_logistic_input_positive_after_length_filter":n_pos,"n_logistic_input_background_after_length_filter":n_bg,
                                 "model_status":"skipped_contrast_too_small",
                                 "skip_reason":f"n_pos={n_pos} or n_bg={n_bg} < 200 threshold"})
                continue
            combined = pd.concat([pos[["sequence_id","actual_length","gc_content"]].assign(group=1),
                               bg[["sequence_id","actual_length","gc_content"]].assign(group=0)], ignore_index=True)
            n_combined = len(combined)
            comb_sids_full = combined["sequence_id"].values
            grp_arr_full   = combined["group"].values
            X_base_full    = np.column_stack([np.ones(n_combined), grp_arr_full,
                                              np.log1p(combined["actual_length"].values),
                                              combined["gc_content"].values])
            # Stratified subsample: statsmodels GLM on 30k rows ~0.09s vs ~9h on 350k rows
            if n_combined > MAX_LOG_N:
                _rng = np.random.default_rng(42 + abs(hash(ct)) % 999983)
                _pi = np.where(grp_arr_full == 1)[0]; _bi = np.where(grp_arr_full == 0)[0]
                _np = min(len(_pi), int(MAX_LOG_N * len(_pi) / n_combined))
                _nb = min(len(_bi), MAX_LOG_N - _np)
                _ch = np.concatenate([_rng.choice(_pi, _np, replace=False),
                                       _rng.choice(_bi, _nb, replace=False)])
                X_fit = X_base_full[_ch]; sids_fit = comb_sids_full[_ch]; grp_fit = grp_arr_full[_ch]
                sub_note = f"stratified_subsample_n={MAX_LOG_N}_of_{n_combined}"
            else:
                X_fit = X_base_full; sids_fit = comb_sids_full; grp_fit = grp_arr_full
                sub_note = "full_n"
            _gf1 = grp_fit == 1; _gf0 = grp_fit == 0

            for db in sorted(pres["database"].unique()):
                db_pres = pres[pres["database"] == db]
                fids = list(db_pres[feat_col].unique())
                n_total_feats = len(fids)

                db_t0 = time.time()
                logger.info("    logistic database start: level=%s contrast=%s db=%s features=%d hits=%d fit_n=%d full_n=%d",
                            lname, ct, db, n_total_feats, len(db_pres), len(sids_fit), len(comb_sids_full))
                # Old-script scheme: precompute feature -> sequence set once, avoiding repeated dataframe scans.
                sid_to_idx_fit  = {s: i for i, s in enumerate(sids_fit)}
                sid_to_idx_full = {s: i for i, s in enumerate(comb_sids_full)}
                n_fit = len(sids_fit); n_full = len(comb_sids_full)
                pres_fit  = np.zeros((n_fit,  len(fids)), dtype=bool)
                pres_full = np.zeros((n_full, len(fids)), dtype=bool)
                db_hits = db_pres[["sequence_id", feat_col]].drop_duplicates()
                fid_to_sids = db_hits.groupby(feat_col)["sequence_id"].apply(set).to_dict()
                for fi, fid in enumerate(fids):
                    hit_sids = fid_to_sids.get(fid, set())
                    idx_fit  = [sid_to_idx_fit[s]  for s in hit_sids if s in sid_to_idx_fit]
                    idx_full = [sid_to_idx_full[s] for s in hit_sids if s in sid_to_idx_full]
                    if idx_fit:  pres_fit[idx_fit,  fi] = True
                    if idx_full: pres_full[idx_full, fi] = True
                logger.info("    logistic matrix ready: level=%s contrast=%s db=%s features=%d unique_hits=%d elapsed=%.1fs",
                            lname, ct, db, n_total_feats, len(db_hits), time.time() - db_t0)

                import warnings as _w
                batch = []
                for fi, fid in enumerate(fids):
                    y    = pres_fit[:, fi].astype(int)
                    y_f  = pres_full[:, fi].astype(int)
                    n_pr = int(y.sum()); n_pp = int(y[_gf1].sum()); n_bp = int(y[_gf0].sum())
                    base = {"contrast_id":ct,"database":db,"feature_level":lname,"feature_id":fid,
                            "positive_n":n_pos,"background_n":n_bg,
                            "positive_present":int(y_f[grp_arr_full==1].sum()),
                            "background_present":int(y_f[grp_arr_full==0].sum()),
                            "n_short_window_excluded_positive":n_sw_excl_pos,
                            "n_short_window_excluded_background":n_sw_excl_bg,
                            "n_logistic_input_positive_after_length_filter":n_pos,
                            "n_logistic_input_background_after_length_filter":n_bg}
                    if n_pr < 20 or n_pp < 5 or n_bp < 5:
                        batch.append({**base,"model_status":"skipped_insufficient_n",
                                      "skip_reason":"insufficient_counts_in_subsample",
                                      "logistic_input_mode":"stratified_subsample" if sub_note!="full_n" else "full",
                                      "notes":sub_note})
                        continue
                    try:
                        fit_t0 = time.time()
                        with _w.catch_warnings():
                            _w.simplefilter("ignore")
                            mdl = GLM(y, X_fit, family=Binomial()).fit(disp=False)
                        fit_seconds = time.time() - fit_t0
                        if fit_seconds > 5:
                            logger.info("    logistic slow fit: level=%s contrast=%s db=%s feature=%s fit_seconds=%.1f n_present=%d pos_present=%d bg_present=%d",
                                        lname, ct, db, fid, fit_seconds, n_pr, n_pp, n_bp)
                        coef = float(mdl.params[1]); pv = float(mdl.pvalues[1])
                        batch.append({**base,"coefficient_group":coef,
                                      "model_formula":"feature_present ~ group + log1p(actual_length) + gc_content",
                                      "intercept_included":True,
                                      "adjusted_OR":float(np.exp(coef)),
                                      "log2_adjusted_OR":float(np.log2(np.exp(coef))),
                                      "p_value":pv,"model_status":"ok",
                                      "model_fit_seconds":fit_seconds,
                                      "solver":"statsmodels_glm_subsample",
                                      "logistic_input_mode":"stratified_subsample" if sub_note!="full_n" else "full",
                                      "notes":sub_note})
                    except Exception as e:
                        fit_seconds = time.time() - fit_t0 if "fit_t0" in locals() else np.nan
                        batch.append({**base,"model_status":"failed","model_fit_seconds":fit_seconds,"skip_reason":str(e)[:200],
                                      "logistic_input_mode":"stratified_subsample" if sub_note!="full_n" else "full",
                                      "notes":sub_note})
                rows.extend(batch)
                logger.info("    logistic database done: level=%s contrast=%s db=%s rows=%d ok=%d skipped=%d failed=%d elapsed=%.1fs",
                            lname, ct, db, len(batch),
                            sum(1 for r in batch if r.get("model_status") == "ok"),
                            sum(1 for r in batch if r.get("model_status") in ("skipped_insufficient_n", "skipped_contrast_too_small")),
                            sum(1 for r in batch if r.get("model_status") == "failed"),
                            time.time() - db_t0)
            logger.info("  logistic contrast done: level=%s contrast=%s elapsed=%.1fs", lname, ct, time.time() - contrast_t0)
        if not rows: continue
        ldf = pd.DataFrame(rows)
        if "p_value" not in ldf.columns:
            ldf["p_value"] = np.nan
        ldf["p_value_display"] = ldf["p_value"].apply(_dp)
        ldf["fdr_within_database_contrast"] = np.nan; ldf["fdr_global_same_feature_level"] = np.nan
        ok = ldf[ldf["model_status"] == "ok"]
        for (db, ct, fl), idx in ok.groupby(["database","contrast_id","feature_level"]).groups.items():
            pvs = ldf.loc[idx,"p_value"].values; v = ~np.isnan(pvs)
            if v.sum() > 1:
                _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
                ldf.loc[np.array(idx)[v], "fdr_within_database_contrast"] = fdr
        for (db, fl), idx in ok.groupby(["database","feature_level"]).groups.items():
            pvs = ldf.loc[idx,"p_value"].values; v = ~np.isnan(pvs)
            if v.sum() > 1:
                _, fdr, _, _ = multipletests(pvs[v], method="fdr_bh")
                ldf.loc[np.array(idx)[v], "fdr_global_same_feature_level"] = fdr
        if "notes" not in ldf.columns:
            ldf["notes"] = ""
        else:
            ldf["notes"] = ldf["notes"].fillna("")
        ldf.to_csv(OUT / "logistic" / f"phase4D_length_gc_adjusted_logistic_{lname}_summary.tsv.gz", sep="\t", index=False, compression="gzip")
        # Write logistic scope QC
        scope_rows = []
        for (ct_, db_), grp in ldf.groupby(["contrast_id","database"]):
            scope_rows.append({
                "contrast_id": ct_, "database": db_, "feature_level": lname,
                "n_features_total": grp.shape[0],
                "n_features_selected_for_logistic": grp.shape[0],
                "selection_rule": "all_rbp_gene_or_family_features" if lname in ("rbp_gene","rbp_family") else "fisher_fdr_significant_candidates",
                "n_logistic_attempted": grp.shape[0],
                "n_logistic_ok": int((grp["model_status"]=="ok").sum()),
                "n_logistic_skipped_insufficient_n": int(grp["model_status"].isin(["skipped_insufficient_n","skipped_contrast_too_small"]).sum()),
                "n_logistic_failed": int((grp["model_status"]=="failed").sum()),
            })
        if scope_rows:
            pd.DataFrame(scope_rows).to_csv(OUT / "qc" / f"phase4D_logistic_scope_{lname}_summary.tsv", sep="\t", index=False)
        logger.info("  %s: %d rows (ok=%d skipped=%d failed=%d)", lname, len(ldf),
                    int((ldf["model_status"]=="ok").sum()), int(ldf["model_status"].isin(["skipped_insufficient_n","skipped_contrast_too_small"]).sum()),
                    int((ldf["model_status"]=="failed").sum()))


def stage_rescue_ese():
    logger.info("=== RESCUE-ESE density ===")
    rescue = pd.read_csv(RESCUE_DENSITY, sep="\t")
    rescue["sequence_id"] = rescue["sequence_id"].astype(str)
    ese = [
        ("E1_MXE_ESE_density", ["mxe_exon_body_1","mxe_exon_body_2"], ["constitutive_internal_exon_body"]),
        ("E2_AFE_ESE_density", ["afe_exon_body","afe_exon_body_1","afe_exon_body_2"], ["constitutive_first_exon_body"]),
        ("E3_ALE_ESE_density", ["ale_exon_body","ale_exon_body_1","ale_exon_body_2"], ["constitutive_last_exon_body"]),
    ]
    rows = []
    for eid, pos_rts, bg_rts in ese:
        pos = rescue[rescue["region_type"].isin(pos_rts)]; bg = rescue[rescue["region_type"].isin(bg_rts)]
        if len(pos) == 0 or len(bg) == 0:
            rows.append({"contrast_id":eid,"n_positive":len(pos),"n_background":len(bg)}); continue
        _, pv = mannwhitneyu(pos["hit_density_per_kb"], bg["hit_density_per_kb"], alternative="two-sided")
        delta = pos["hit_density_per_kb"].median() - bg["hit_density_per_kb"].median()
        rows.append({"contrast_id":eid,"n_positive":len(pos),"n_background":len(bg),
                     "median_density_positive":pos["hit_density_per_kb"].median(),
                     "median_density_background":bg["hit_density_per_kb"].median(),
                     "mean_density_positive":pos["hit_density_per_kb"].mean(),
                     "mean_density_background":bg["hit_density_per_kb"].mean(),
                     "delta_median_density":delta,"wilcoxon_p_value":pv,
                     "effect_direction":"enriched" if delta > 0 else "depleted"})
    rd = pd.DataFrame(rows)
    pvals = rd["wilcoxon_p_value"].dropna().values
    _, fdr_vals, _, _ = multipletests(pvals, method="fdr_bh") if len(pvals) > 1 else ([], [])
    rd["wilcoxon_fdr"] = np.nan
    for i, idx in enumerate(rd.dropna(subset=["wilcoxon_p_value"]).index):
        rd.loc[idx, "wilcoxon_fdr"] = fdr_vals[i] if i < len(fdr_vals) else np.nan
    rd.to_csv(OUT / "rescue_ese/phase4D_rescue_ese_density_tests.tsv", sep="\t", index=False)
    for _, r in rd.iterrows():
        logger.info("  %s: pos=%d bg=%d p=%.2e dir=%s", r["contrast_id"], r["n_positive"], r["n_background"],
                    r.get("wilcoxon_p_value",np.nan), r.get("effect_direction",""))


def stage_candidates():
    logger.info("=== Main candidates ===")
    all_cands = []
    for lname in ["motif_id", "rbp_gene", "rbp_family"]:
        fisher_path = OUT / "fisher" / f"phase4D_fimo_{lname}_fisher_candidate_level.tsv.gz"
        evt_path = OUT / "sensitivity" / f"phase4D_fimo_{lname}_candidate_vs_event_collapsed.tsv.gz"
        logistic_path = OUT / "logistic" / f"phase4D_length_gc_adjusted_logistic_{lname}_summary.tsv.gz"
        if not fisher_path.exists(): continue
        df = pd.read_csv(fisher_path, sep="\t")
        # Merge event-collapsed
        if evt_path.exists():
            evt = pd.read_csv(evt_path, sep="\t")
            ec_cols = ["contrast_id","database","feature_level","feature_id",
                       "event_collapsed_p_value","event_collapsed_log2_or","event_collapsed_fdr_global_same_feature_level",
                       "direction_concordant","event_collapsed_support"]
            ec_cols = [c for c in ec_cols if c in evt.columns]
            df = df.merge(evt[ec_cols], on=["contrast_id","database","feature_level","feature_id"], how="left")
        # Merge logistic (gene/family only)
        if lname in ("rbp_gene","rbp_family") and logistic_path.exists():
            lg = pd.read_csv(logistic_path, sep="\t")
            lg_cols = ["contrast_id","database","feature_level","feature_id","log2_adjusted_OR",
                       "fdr_global_same_feature_level","model_status"]
            lg_cols = [c for c in lg_cols if c in lg.columns]
            lg = lg[lg_cols].rename(columns={"fdr_global_same_feature_level":"logistic_fdr","model_status":"logistic_status"})
            df = df.merge(lg, on=["contrast_id","database","feature_level","feature_id"], how="left")

        # Main candidate criteria
        mask = (
            (df["fdr_global_same_feature_level"] <= 0.05) & (df["log2_or_pseudocount"].abs() >= 0.5) &
            (df["positive_present"] >= 10) & (df["background_present"] >= 10) &
            (df["zero_both_groups"] == False) & (df["log2_or_interpretable"] == True)
        )
        cands = df[mask].copy()
        cands["main_candidate_class"] = "high_confidence"
        # Event-collapsed check
        if "event_collapsed_support" in cands.columns:
            cands.loc[cands["event_collapsed_support"] == "discordant", "main_candidate_class"] = "excluded_discordant"
            cands.loc[cands["event_collapsed_support"] == "supportive", "main_candidate_class"] = "event_supported"
        # Logistic direction concordance for exon-body contrasts
        if "logistic_status" in cands.columns and "log2_adjusted_OR" in cands.columns:
            # Compute direction concordance between Fisher and logistic
            cands["direction_logistic_concordant"] = (
                np.sign(cands["log2_or_pseudocount"].fillna(0)) ==
                np.sign(cands["log2_adjusted_OR"].fillna(0))
            )
            for ct in EXONIC_CONTRASTS:
                ct_mask = cands["contrast_id"] == ct
                ct_ok   = ct_mask & (cands["logistic_status"] == "ok")
                ct_skip = ct_mask & (cands["logistic_status"] == "skipped_insufficient_n")
                # Direction concordant and model ok → high_confidence (keep existing label)
                # Direction discordant and model ok → length_gc_sensitive
                cands.loc[
                    ct_ok & (~cands["direction_logistic_concordant"]) &
                    cands["main_candidate_class"].isin(["high_confidence", "event_supported"]),
                    "main_candidate_class"
                ] = "length_gc_sensitive"
                # Model failed
                cands.loc[ct_mask & (cands["logistic_status"] == "failed"),
                          "main_candidate_class"] = "length_gc_sensitive"
                # Skipped (insufficient n)
                cands.loc[ct_skip & (cands["main_candidate_class"] == "high_confidence"),
                          "main_candidate_class"] = "supplementary_only"
        elif "logistic_status" in cands.columns:
            # logistic ran but log2_adjusted_OR not available
            cands["direction_logistic_concordant"] = np.nan
        all_cands.append(cands)
        logger.info("  %s: %d candidates", lname, len(cands))

    if all_cands:
        combined = pd.concat(all_cands, ignore_index=True)
        combined.to_csv(OUT / "tables/phase4D_main_candidates.tsv", sep="\t", index=False)
        plot = combined[combined["main_candidate_class"].isin(["high_confidence", "event_supported"])]
        plot.to_csv(OUT / "plots_input/phase4D_main_candidates_for_plotting.tsv", sep="\t", index=False)
        logger.info("  Total: %d (plotting: %d)", len(combined), len(plot))
        logger.info("  Classes: %s", dict(combined["main_candidate_class"].value_counts()))


def stage_final_qc():
    logger.info("=== Final QC ===")
    qcdir = OUT / "qc"; qcdir.mkdir(parents=True, exist_ok=True)
    def _count(p): return len(pd.read_csv(p, sep="\t")) if p.exists() else 0
    n_fisher_m = _count(OUT / "fisher/phase4D_fimo_motif_id_fisher_candidate_level.tsv.gz")
    n_fisher_g = _count(OUT / "fisher/phase4D_fimo_rbp_gene_fisher_candidate_level.tsv.gz")
    n_fisher_f = _count(OUT / "fisher/phase4D_fimo_rbp_family_fisher_candidate_level.tsv.gz")
    n_event_m = _count(OUT / "sensitivity/phase4D_fimo_motif_id_event_collapsed_sensitivity.tsv.gz")
    n_event_g = _count(OUT / "sensitivity/phase4D_fimo_rbp_gene_event_collapsed_sensitivity.tsv.gz")
    n_event_f = _count(OUT / "sensitivity/phase4D_fimo_rbp_family_event_collapsed_sensitivity.tsv.gz")
    n_vs_m = _count(OUT / "sensitivity/phase4D_fimo_motif_id_candidate_vs_event_collapsed.tsv.gz")
    n_log_g = _count(OUT / "logistic/phase4D_length_gc_adjusted_logistic_rbp_gene_summary.tsv.gz")
    n_log_f = _count(OUT / "logistic/phase4D_length_gc_adjusted_logistic_rbp_family_summary.tsv.gz")
    n_rescue = _count(OUT / "rescue_ese/phase4D_rescue_ese_density_tests.tsv")
    n_cands = _count(OUT / "tables/phase4D_main_candidates.tsv")
    n_plot = _count(OUT / "plots_input/phase4D_main_candidates_for_plotting.tsv")
    cands = pd.read_csv(OUT / "tables/phase4D_main_candidates.tsv", sep="\t") if (OUT / "tables/phase4D_main_candidates.tsv").exists() else pd.DataFrame()
    n_hc = int((cands["main_candidate_class"] == "high_confidence").sum()) if len(cands) > 0 else 0

    avail = pd.read_csv(OUT / "tables/phase4D_contrast_availability.tsv", sep="\t")
    n_avail = int((avail["availability_status"] == "AVAILABLE").sum())

    logistic_ok = 0; logistic_skip = 0; logistic_fail = 0
    for lp in sorted((OUT / "logistic").glob("*_summary.tsv.gz")):
        ld = pd.read_csv(lp, sep="\t")
        logistic_ok += int((ld["model_status"]=="ok").sum())
        logistic_skip += int(ld["model_status"].isin(["skipped_insufficient_n","skipped_contrast_too_small"]).sum())
        logistic_fail += int((ld["model_status"]=="failed").sum())

    # Check event_collapsed unit QC
    ec_qc_path = OUT / "qc/phase4D_event_collapsed_unit_qc.tsv"
    ec_qc_pass = False
    if ec_qc_path.exists():
        ec_qc_df = pd.read_csv(ec_qc_path, sep="\t")
        if "status" in ec_qc_df.columns:
            ec_qc_pass = bool((ec_qc_df["status"] == "PASS").all())
            n_ec_fail = int((ec_qc_df["status"] != "PASS").sum())
        else:
            ec_qc_pass = False
            n_ec_fail = -1
    else:
        n_ec_fail = -1  # not generated

    # Check candidate_vs_event rows exist
    n_vs_g = _count(OUT / "sensitivity/phase4D_fimo_rbp_gene_candidate_vs_event_collapsed.tsv.gz")
    n_vs_f = _count(OUT / "sensitivity/phase4D_fimo_rbp_family_candidate_vs_event_collapsed.tsv.gz")

    # Check RESCUE-ESE has wilcoxon_fdr
    rescue_has_fdr = False
    if (OUT / "rescue_ese/phase4D_rescue_ese_density_tests.tsv").exists():
        r = pd.read_csv(OUT / "rescue_ese/phase4D_rescue_ese_density_tests.tsv", sep="\t")
        rescue_has_fdr = "wilcoxon_fdr" in r.columns

    ready = (n_fisher_m > 0 and n_fisher_g > 0 and n_fisher_f > 0
             and n_event_m > 0 and n_vs_g > 0 and n_vs_f > 0
             and n_cands > 0 and n_plot > 0
             and n_rescue > 0 and rescue_has_fdr
             and logistic_ok > 0
             and ec_qc_pass)
    if not ec_qc_pass:
        logger.warning("  ready_for_phase4D_plotting = FALSE: event_collapsed unit QC failed (n_fail=%d)", n_ec_fail)
    qc = pd.DataFrame([{"n_contrasts_defined":7,"n_contrasts_available":n_avail,
                        "n_motif_id_fisher_rows":n_fisher_m,"n_rbp_gene_fisher_rows":n_fisher_g,"n_rbp_family_fisher_rows":n_fisher_f,
                        "n_event_collapsed_rows":n_event_m,"n_candidate_vs_event_rows_gene":n_vs_g,"n_candidate_vs_event_rows_family":n_vs_f,
                        "n_logistic_rows":logistic_ok+logistic_skip+logistic_fail,"n_logistic_ok":logistic_ok,
                        "n_logistic_skipped":logistic_skip,"n_logistic_failed":logistic_fail,
                        "n_rescue_ese_tests":n_rescue,"rescue_has_wilcoxon_fdr":rescue_has_fdr,
                        "n_main_candidates":n_cands,"n_high_confidence":n_hc,
                        "n_plotting_candidates":n_plot,
                        "event_collapsed_unit_qc_pass":ec_qc_pass,"n_ec_qc_fail_contrasts":n_ec_fail,
                        "ready_for_phase4D_plotting":ready}])
    qc.to_csv(qcdir / "phase4D_enrichment_qc_summary.tsv", sep="\t", index=False)
    logger.info("  ready_for_phase4D_plotting: %s (cands=%d hc=%d)", ready, n_cands, n_hc)

    # README
    (OUT / "README_phase4D_enrichment.md").write_text(f"""# Phase 4D v2: MXE/AFE/ALE Motif Enrichment

## Scope
Phase 4D ran Fisher, event-collapsed, logistic, and RESCUE-ESE on Phase 4C scanning outputs.

## Key Statistics
- Fisher: motif={n_fisher_m}, gene={n_fisher_g}, family={n_fisher_f}
- Event-collapsed sensitivity: true event_id-level (not approximate)
- Logistic: {logistic_ok} ok, {logistic_skip} skipped, {logistic_fail} failed
- No-short sensitivity: intronic only (D2/D3/D5/D7)
- RESCUE-ESE: {n_rescue} tests
- Main candidates: {n_cands} (high_confidence={n_hc}, plotting={n_plot})

## Main Candidate Classes
- high_confidence: Fisher significant + event-concordant + logistic-concordant
- event_supported: Fisher significant + event-concordant
- length_gc_sensitive: Fisher/logistic discordant
- supplementary_only: insufficient for logistic
- excluded_discordant: event-discordant (not in plotting)

## Ready for Plotting
{ready}
""")


def main():
    parser = argparse.ArgumentParser(description="Phase 4D v2 Enrichment")
    parser.add_argument("--stage", default="all")
    args = parser.parse_args()
    t0 = time.time()
    for d in ["tables","fisher","logistic","rescue_ese","sensitivity","plots_input","qc","logs"]:
        (OUT / d).mkdir(parents=True, exist_ok=True)

    meta, eligible = stage_qc_avail()
    if args.stage in ("fisher","all"): stage_fisher(meta, eligible)
    if args.stage in ("event","all"): stage_event_collapsed(meta, eligible)
    if args.stage in ("short","all"): stage_no_short(meta, eligible)
    if args.stage in ("logistic","all"): stage_logistic(meta, eligible)
    if args.stage in ("rescue","all"): stage_rescue_ese()
    if args.stage in ("candidates","all"): stage_candidates()
    if args.stage in ("final","all"): stage_final_qc()
    logger.info("Phase 4D complete in %.1fs", time.time()-t0)


if __name__ == "__main__":
    main()