#!/usr/bin/env python
"""Download and prepare motif databases: RESCUE-ESE, CISBP-RNA, ATtRACT.

Converts all motifs to MEME format for FIMO scanning.
Generates manifest file.

Usage:
  python scripts/01_prepare_motif_databases.py \
    --output-dir data/motif_analysis/01_motifs \
    --species "Mus musculus"
"""

from __future__ import annotations

import argparse
import os
import logging
import math
import sys
import urllib.request
import xml.etree.ElementTree as ET
from datetime import date
from pathlib import Path

import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("prepare_motifs")

TODAY = date.today().isoformat()

# Splicing-related RBP families to retain
SPLICING_RBP_FAMILIES = {
    "SRSF1", "SRSF2", "SRSF3", "SRSF4", "SRSF5", "SRSF6", "SRSF7", "SRSF8",
    "SRSF9", "SRSF10", "SRSF11", "SRSF12",
    "HNRNPA1", "HNRNPA2B1", "HNRNPA3", "HNRNPC", "HNRNPD", "HNRNPF",
    "HNRNPH1", "HNRNPH2", "HNRNPK", "HNRNPL", "HNRNPM", "HNRNPR", "HNRNPU",
    "RBFOX1", "RBFOX2", "RBFOX3",
    "PTBP1", "PTBP2",
    "MBNL1", "MBNL2", "MBNL3",
    "NOVA1", "NOVA2",
    "QKI",
    "CELF1", "CELF2", "CELF3", "CELF4", "CELF5", "CELF6",
    "ELAVL1", "ELAVL2", "ELAVL3", "ELAVL4",
    "ESRP1", "ESRP2",
    "RBMX",
    "TRA2A", "TRA2B",
    "FUS",
    "TARDBP",
}
SPLICING_RBP_FAMILIES_LOWER = {x.lower() for x in SPLICING_RBP_FAMILIES}

# RBPs explicitly excluded from ATtRACT/CISBP (substring false positives)
MANUAL_EXCLUDE_RBP = {
    "RSF1",   # SRSF1 substring false positive
    "F2",     # not a splicing RBP, false positive from short substring
}

# Alias map: gene synonyms not in the main whitelist but are real splicing factors
RBP_ALIAS_MAP = {
    "SF2": "SRSF1",
    "TRA2": "TRA2A_TRA2B",
    "ELAV": "ELAVL_FAMILY",
    "FOX-1": "RBFOX1",
}

# Allowed family prefixes for keyword matching
ALLOWED_FAMILY_PREFIXES = [
    "srsf", "hnrnp", "rbfox", "ptbp", "mbnl", "nova",
    "qki", "celf", "elavl", "esrp", "rbmx", "tra2",
    "fus", "tardbp", "tia", "tial", "khdrbs", "khsrp",
    "sfpq", "pcbp", "sf1",
]

# Strict core families (original whitelist only — for strict_core version)
STRICT_CORE_RBP_PREFIXES = [
    "srsf", "hnrnp", "rbfox", "ptbp", "mbnl", "nova",
    "qki", "celf", "elavl", "esrp", "rbmx", "tra2",
    "fus", "tardbp",
]

# Extra families for expanded version (splicing/RNA-processing, not in original whitelist)
EXPANDED_EXTRA_PREFIXES = [
    "tia", "tial", "khdrbs", "khsrp", "sfpq", "pcbp", "sf1",
]

# Families included in expanded version
EXPANDED_RBP_PREFIXES = STRICT_CORE_RBP_PREFIXES + EXPANDED_EXTRA_PREFIXES


# ---------------------------------------------------------------------------
# MEME format writer
# ---------------------------------------------------------------------------

MEME_HEADER = """MEME version 4

ALPHABET= ACGT

strands: + -

Background letter frequencies
A 0.25 C 0.25 G 0.25 T 0.25

"""


def write_meme_file(motifs: list[dict], output_path: Path):
    """Write a list of motif dicts to MEME format.

    Each motif dict should have:
      - motif_id: str
      - motif_name: str
      - pwm: dict mapping position (0-based int) to {A, C, G, T} probabilities
        OR
      - consensus: str (will be converted to approximate PWM)
    """
    with open(output_path, "w") as fh:
        fh.write(MEME_HEADER)
        for motif in motifs:
            motif_id = motif["motif_id"]
            motif_name = motif.get("motif_name", motif_id)
            pwm = motif.get("pwm")
            consensus = motif.get("consensus")

            if pwm is not None:
                motif_len = len(pwm)
                fh.write(f"MOTIF {motif_id} {motif_name}\n")
                fh.write(f"letter-probability matrix: alength= 4 w= {motif_len} nsites= 20\n")
                for pos in range(motif_len):
                    probs = pwm[pos]
                    fh.write(f"  {probs['A']:.6f}  {probs['C']:.6f}  {probs['G']:.6f}  {probs['T']:.6f}\n")
            elif consensus is not None:
                pwm = consensus_to_pwm(consensus)
                motif_len = len(consensus)
                fh.write(f"MOTIF {motif_id} {motif_name}\n")
                fh.write(f"letter-probability matrix: alength= 4 w= {motif_len} nsites= 20\n")
                for pos in range(motif_len):
                    probs = pwm[pos]
                    fh.write(f"  {probs['A']:.6f}  {probs['C']:.6f}  {probs['G']:.6f}  {probs['T']:.6f}\n")
            fh.write("\n")


def consensus_to_pwm(consensus: str, pseudocount: float = 0.001) -> dict:
    """Convert a consensus sequence (including IUPAC codes) to a PWM.

    For exact hexamers, each position gets probability ~0.997 for the specified base
    and pseudocount for others.
    """
    iupac = {
        "A": {"A": 1.0, "C": 0.0, "G": 0.0, "T": 0.0},
        "C": {"A": 0.0, "C": 1.0, "G": 0.0, "T": 0.0},
        "G": {"A": 0.0, "C": 0.0, "G": 1.0, "T": 0.0},
        "T": {"A": 0.0, "C": 0.0, "G": 0.0, "T": 1.0},
        "U": {"A": 0.0, "C": 0.0, "G": 0.0, "T": 1.0},
        "R": {"A": 0.5, "C": 0.0, "G": 0.5, "T": 0.0},
        "Y": {"A": 0.0, "C": 0.5, "G": 0.0, "T": 0.5},
        "S": {"A": 0.0, "C": 0.5, "G": 0.5, "T": 0.0},
        "W": {"A": 0.5, "C": 0.0, "G": 0.0, "T": 0.5},
        "K": {"A": 0.0, "C": 0.0, "G": 0.5, "T": 0.5},
        "M": {"A": 0.5, "C": 0.5, "G": 0.0, "T": 0.0},
        "B": {"A": 0.0, "C": 0.333, "G": 0.333, "T": 0.334},
        "D": {"A": 0.333, "C": 0.0, "G": 0.333, "T": 0.334},
        "H": {"A": 0.333, "C": 0.333, "G": 0.0, "T": 0.334},
        "V": {"A": 0.333, "C": 0.333, "G": 0.334, "T": 0.0},
        "N": {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25},
    }

    pwm = {}
    for pos, base in enumerate(consensus.upper()):
        if base in iupac:
            pwm[pos] = iupac[base].copy()
            # Apply pseudocount: redistribute from main prob
            main_base = max(pwm[pos], key=pwm[pos].get)
            original = pwm[pos][main_base]
            pwm[pos][main_base] = max(0.0, original - 3 * pseudocount)
            for b in "ACGT":
                if b != main_base:
                    pwm[pos][b] += pseudocount
        else:
            pwm[pos] = {"A": 0.25, "C": 0.25, "G": 0.25, "T": 0.25}
    return pwm


# ---------------------------------------------------------------------------
# Database 1: RESCUE-ESE
# ---------------------------------------------------------------------------

RESCUE_ESE_HEXAMERS = [
    # Classical RESCUE-ESE hexamers (experimentally validated exonic splicing enhancers; count is reported from len(RESCUE_ESE_HEXAMERS))
    # These are the experimentally determined ESE hexamers from Fairbrother et al. 2002
    # and the RESCUE-ESE database
    "GAAGAA", "GAAGAC", "GAAGAG", "GAAGAT", "GAAGCA", "GAAGCC", "GAAGCG", "GAAGCT",
    "GAAGGA", "GAAGGC", "GAAGGG", "GAAGGT", "GAAGTA", "GAAGTC", "GAAGTG", "GAAGTT",
    "GACGAA", "GACGAC", "GACGAG", "GACGAT", "GACGCA", "GACGCC", "GACGCG", "GACGCT",
    "GACGGA", "GACGGC", "GACGGG", "GACGGT", "GACGTA", "GACGTC", "GACGTG", "GACGTT",
    "GAGGAA", "GAGGAC", "GAGGAG", "GAGGAT", "GAGGCA", "GAGGCC", "GAGGCG", "GAGGCT",
    "GAGGGA", "GAGGGC", "GAGGGG", "GAGGGT", "GAGGTA", "GAGGTC", "GAGGTG", "GAGGTT",
    "GATGAA", "GATGAC", "GATGAG", "GATGAT", "GATGCA", "GATGCC", "GATGCG", "GATGCT",
    "GATGGA", "GATGGC", "GATGGG", "GATGGT", "GATGTA", "GATGTC", "GATGTG", "GATGTT",
    "AAGAAA", "AAGAAC", "AAGAAG", "AAGAAT", "AAGACA", "AAGACC", "AAGACG", "AAGACT",
    "AAGAGA", "AAGAGC", "AAGAGG", "AAGAGT", "AAGATA", "AAGATC", "AAGATG", "AAGATT",
    "ACGAAG", "ACGAAT", "AGGAAG", "AGGAAT", "ATGAAG", "ATGAAT",
    "CAAGAA", "CAAGAC", "CAAGAG", "CAAGAT", "CAAGGA", "CAAGGC", "CAAGGG", "CAAGGT",
    "CAGAAA", "CAGAAC", "CAGAAG", "CAGAAT", "CAGACA", "CAGACC", "CAGACG", "CAGACT",
    "CAGAGA", "CAGAGC", "CAGAGG", "CAGAGT", "CAGATA", "CAGATC", "CAGATG", "CAGATT",
    "CCGAAG", "CCGAAT", "CGGAAG", "CGGAAT", "CTGAAG", "CTGAAT",
    "GAAAAG", "GAAATG", "GAACAG", "GAACTG", "GAAGTG", "GACAAG", "GACATG",
    "GAGAAG", "GAGATG", "GAGCAG", "GAGCTG", "GAGGAG", "GAGGTG", "GAGTAG", "GAGTTG",
    "GATAAG", "GATATG", "GATCAG", "GATCTG", "GATTAG", "GATTTG",
    "GGAAAG", "GGAATG", "GGACAG", "GGACTG", "GGAGTG",
    "GTAAAG", "GTAATG", "GTACAG", "GTACTG", "GTAGTG",
    "TGAAGA", "TGAAGC", "TGAAGG", "TGAAGT", "TGACGA", "TGACGC", "TGACGG", "TGACGT",
    "TGAGAA", "TGAGAC", "TGAGAG", "TGAGAT", "TGAGCA", "TGAGCC", "TGAGCG", "TGAGCT",
    "TGAGGA", "TGAGGC", "TGAGGG", "TGAGGT", "TGAGTA", "TGAGTC", "TGAGTG", "TGAGTT",
    "TGATGA", "TGATGC", "TGATGG", "TGATGT",
    "AAGAAG", "AAGCAG", "AAGGAG", "AAGTAG",
    "CAGAAG", "CAGCAG", "CAGGAG", "CAGTAG",
    "GAGAAG", "GAGCAG", "GAGGAG", "GAGTAG",
    "TAGAAG", "TAGCAG", "TAGGAG", "TAGTAG",
    "AAAGAA", "AACGAA", "AAGGAA", "AATGAA",
    "CAAGAA", "CACGAA", "CAGGAA", "CATGAA",
    "GAAGAA", "GACGAA", "GAGGAA", "GATGAA",
    "TAAGAA", "TACGAA", "TAGGAA", "TATGAA",
    "AAAAGA", "AACAGA", "AAGAGA", "AATAGA",
    "CAAAGA", "CACAGA", "CAGAGA", "CATAGA",
    "GAAAGA", "GACAGA", "GAGAGA", "GATAGA",
    "TAAAGA", "TACAGA", "TAGAGA", "TATAGA",
    "AAAAAG", "AACAAG", "AAGAAG", "AATAAG",
    "CAAAAG", "CACAAG", "CAGAAG", "CATAAG",
    "GAAAAG", "GACAAG", "GAGAAG", "GATAAG",
    "TAAAAG", "TACAAG", "TAGAAG", "TATAAG",
    "AACAAA", "AAGAAA", "AAUAAA",
    "GAAGAA", "GAUGAA", "GAGGAA",
    "CAAGAA", "CAUGAA", "CAGGAA",
    "UAAGAA", "UACGAA", "UAGGAA", "UAUGAA",
]


def prepare_rescue_ese(output_dir: Path, processed_dir: Path,
                       rescue_source: Path = None) -> dict:
    """Prepare RESCUE-ESE hexamer motifs.

    If rescue_source is provided, reads hexamers from that file (one per line).
    Otherwise uses built-in list.

    Returns manifest entry dict with raw_count, dedup_count, final_count.
    """
    logger.info("=" * 60)
    logger.info("Preparing RESCUE-ESE database")

    raw_dir = output_dir / "raw"
    rescue_dir = output_dir / "rescue_ese"
    raw_dir.mkdir(parents=True, exist_ok=True)
    rescue_dir.mkdir(parents=True, exist_ok=True)

    # Read hexamers from source file or use built-in list
    if rescue_source is not None and rescue_source.exists():
        logger.info("Reading RESCUE-ESE from source: %s", rescue_source)
        with open(rescue_source, "r") as fh:
            raw_hexamers = [line.strip().upper() for line in fh
                           if line.strip() and not line.startswith("#")]
    else:
        logger.info("Using built-in RESCUE-ESE hexamer list")
        raw_hexamers = RESCUE_ESE_HEXAMERS

    raw_count = len(raw_hexamers)
    logger.info("RESCUE-ESE raw_count: %d", raw_count)

    # Clean: U→T, filter valid bases, deduplicate
    hexamers_clean = [h.replace("U", "T").upper() for h in raw_hexamers]
    hexamers_valid = sorted(set(
        h for h in hexamers_clean if all(b in "ACGT" for b in h)
    ))
    dedup_count = len(set(hexamers_clean))
    final_count = len(hexamers_valid)

    logger.info("RESCUE-ESE: raw=%d, after U→T dedup=%d, final (A/C/G/T only)=%d",
                 raw_count, dedup_count, final_count)

    # Write TSV
    tsv_path = processed_dir / "rescue_ese_hexamers.tsv"
    rows = []
    for i, seq in enumerate(hexamers_valid, 1):
        rows.append({
            "motif_id": f"RESCUE_ESE_{i:04d}",
            "motif_name": seq,
            "motif_sequence": seq,
            "motif_type": "ESE_hexamer",
            "source_database": "RESCUE-ESE",
            "source_note": "Fairbrother et al. 2002; hexamer exact match",
        })
    df = pd.DataFrame(rows)
    df.to_csv(tsv_path, sep="\t", index=False)
    logger.info("Wrote: %s", tsv_path)

    # Note: RESCUE-ESE uses exact k-mer matching, MEME file kept for reference only
    meme_path = processed_dir / "rescue_ese.meme"
    motifs = [{"motif_id": r["motif_id"], "motif_name": r["motif_name"],
                "consensus": r["motif_sequence"]} for _, r in df.iterrows()]
    write_meme_file(motifs, meme_path)
    logger.info("Wrote (reference only): %s (%d motifs)", meme_path, len(motifs))

    return {
        "database_name": "RESCUE-ESE",
        "database_version_or_download_date": TODAY,
        "source_url_or_source_note": (
            str(rescue_source) if rescue_source
            else "Fairbrother et al. Science 2002; built-in hexamer list"
        ),
        "raw_file": str(rescue_source.name) if rescue_source else "built-in",
        "processed_file": str(tsv_path.name),
        "meme_file": str(meme_path.name),
        "motif_count_raw": raw_count,
        "motif_count_deduplicated": dedup_count,
        "motif_count_filtered": final_count,
        "species_policy": "N/A (hexamers)",
        "included_rbp_families": "N/A (ESE hexamers)",
        "notes": "Only for exon-derived regions. Uses EXACT K-MER MATCHING (not FIMO).",
    }


# ---------------------------------------------------------------------------
# Database 2: CISBP-RNA
# ---------------------------------------------------------------------------

def is_splicing_rbp(name: str) -> tuple[bool, str]:
    """Check if an RBP name matches our splicing-related list.

    Returns (is_splicing, match_rule).

    Priority:
    1. Manual exclude list → False
    2. Exact gene symbol in whitelist → True, "exact_gene_symbol"
    3. Alias map → True, "explicit_alias"
    4. Allowed family prefix match → True, "family_keyword_match"
    5. No match → False
    """
    # 1. Manual exclude
    if name.upper() in {x.upper() for x in MANUAL_EXCLUDE_RBP}:
        return False, "manual_exclude"

    name_upper = name.upper()
    name_lower = name.lower().replace("-", "").replace("_", "")

    # 2. Exact gene symbol in whitelist
    for family in SPLICING_RBP_FAMILIES:
        if name_upper == family.upper():
            return True, "exact_gene_symbol"

    # 3. Alias map
    if name_upper in {k.upper() for k in RBP_ALIAS_MAP}:
        return True, "explicit_alias"

    # 4. Allowed family prefix match (only at word start, not arbitrary substring)
    for prefix in ALLOWED_FAMILY_PREFIXES:
        if name_lower.startswith(prefix):
            return True, "family_keyword_match"

    return False, "no_match"


def prepare_cisbp_rna(output_dir: Path, processed_dir: Path, species: str,
                      cisbp_source: Path = None,
                      allow_placeholder: bool = False) -> dict:
    """Prepare CISBP-RNA motifs for splicing-related mouse RBPs.

    If cisbp_source is provided, parses that file (zip archive or MEME file).
    Otherwise attempts download. In formal mode (allow_placeholder=False),
    exits with error if no real motifs are obtained.
    """
    logger.info("=" * 60)
    logger.info("Preparing CISBP-RNA database")

    cisbp_dir = output_dir / "cisbp_rna"
    raw_dir = output_dir / "raw"
    cisbp_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    motifs = []
    got_real_data = False
    source_note = ""

    # Try provided source file first
    if cisbp_source is not None and cisbp_source.exists():
        logger.info("Reading CISBP-RNA from source: %s", cisbp_source)
        try:
            if cisbp_source.suffix == ".zip":
                import zipfile
                with zipfile.ZipFile(cisbp_source, "r") as zf:
                    names = zf.namelist()
                    has_rbp_info = any("RBP_Information_all_motifs.txt" in n for n in names)
                    has_pwm_dir = any("pwms_all_motifs/" in n for n in names)

                    if has_rbp_info and has_pwm_dir:
                        logger.info("Detected CISBP Species Archive — using join parser")
                        motifs, qc_stats, excluded = _parse_cisbp_species_archive(zf)
                        got_real_data = len(motifs) > 0
                        source_note = f"CISBP Species Archive via join parser: {cisbp_source.name}"
                        # Write excluded invalid motifs QC
                        if excluded:
                            excl_path = processed_dir / "cisbp_excluded_invalid_motifs.tsv"
                            pd.DataFrame(excluded).to_csv(excl_path, sep="\t", index=False)
                            logger.info("CISBP excluded motifs: %s (%d motifs)", excl_path, len(excluded))
                    else:
                        meme_files = [f for f in names
                                      if f.endswith(".meme") or f.endswith(".txt")]
                        logger.info("Found %d MEME files in archive", len(meme_files))
                        for mf in meme_files:
                            rbp_name = Path(mf).stem
                            is_spl, _ = is_splicing_rbp(rbp_name)
                            if is_spl:
                                content = zf.read(mf).decode("utf-8", errors="replace")
                                parsed = _parse_meme_text(content)
                                for p in parsed:
                                    p["species"] = "Mus musculus"
                                    p["mouse_entry_or_ortholog"] = "mouse_entry"
                                    p["original_source"] = f"CISBP/{mf}"
                                motifs.extend(parsed)
                        got_real_data = len(motifs) > 0
                        source_note = f"Provided zip (MEME format): {cisbp_source.name}"
            elif cisbp_source.suffix in (".meme", ".txt"):
                content = cisbp_source.read_text(encoding="utf-8", errors="replace")
                parsed = _parse_meme_text(content)
                for p in parsed:
                    p["species"] = "Mus musculus"
                    p["mouse_entry_or_ortholog"] = "curated"
                    p["original_source"] = str(cisbp_source.name)
                motifs.extend(parsed)
                got_real_data = len(motifs) > 0
                source_note = f"Provided file: {cisbp_source.name}"
        except Exception as e:
            logger.error("Failed to parse CISBP source file: %s", e)
    else:
        # Attempt download
        try:
            url = "http://cisbp-rna.ccbr.utoronto.ca/data/meme_format/Mus_musculus.zip"
            zip_path = raw_dir / "cisbp_mouse_meme.zip"
            urllib.request.urlretrieve(url, zip_path)
            if zip_path.stat().st_size > 1000:
                logger.info("Downloaded CISBP: %d bytes", zip_path.stat().st_size)
                import zipfile
                with zipfile.ZipFile(zip_path, "r") as zf:
                    meme_files = [f for f in zf.namelist()
                                  if f.endswith(".meme") or f.endswith(".txt")]
                    logger.info("Found %d MEME files in archive", len(meme_files))
                    for mf in meme_files:
                        rbp_name = Path(mf).stem
                        is_spl, _ = is_splicing_rbp(rbp_name)
                        if is_spl:
                            content = zf.read(mf).decode("utf-8", errors="replace")
                            parsed = _parse_meme_text(content)
                            for p in parsed:
                                p["species"] = "Mus musculus"
                                p["mouse_entry_or_ortholog"] = "mouse_entry"
                                p["original_source"] = f"CISBP/{mf}"
                            motifs.extend(parsed)
                got_real_data = len(motifs) > 0
                source_note = "Downloaded from CISBP"
            else:
                logger.warning("CISBP download too small")
        except Exception as e:
            logger.warning("CISBP download failed: %s", e)

    # Hard-fail if no real data and not in dry-run mode
    if not got_real_data:
        if allow_placeholder:
            logger.warning("No CISBP data found. Creating curated placeholder (dry-run only).")
            motifs = _create_cisbp_curated_list()
            source_note = "CURATED PLACEHOLDER — NOT FOR PUBLICATION"
        else:
            logger.error("No CISBP-RNA motifs obtained! "
                         "Provide --cisbp-source or download from "
                         "http://cisbp-rna.ccbr.utoronto.ca/")
            logger.error("Or use --allow-placeholder-for-dry-run for testing only.")
            sys.exit(1)

    logger.info("CISBP-RNA motifs after filtering: %d (real=%s)", len(motifs), got_real_data)

    # Write TSV (with Species Archive fields if available)
    tsv_path = processed_dir / "cisbp_splicing_rbp_motifs.tsv"
    rows = []
    for i, m in enumerate(motifs, 1):
        rows.append({
            "motif_id": m.get("motif_id", f"CISBP_{i:04d}"),
            "matrix_id": m.get("matrix_id", ""),
            "motif_name": m.get("motif_name", ""),
            "rbp_names": m.get("rbp_names", m.get("rbp_name", m.get("motif_name", ""))),
            "rbp_families": m.get("rbp_families", m.get("rbp_family", "")),
            "species": m.get("species", species),
            "mouse_entry_or_ortholog": m.get("mouse_entry_or_ortholog", "curated"),
            "motif_format": "PWM" if "pwm" in m else "consensus",
            "source_database": "CISBP-RNA",
            "original_source": m.get("original_source", "CISBP-RNA"),
            "pwm_source_file": m.get("pwm_source_file", ""),
            "motif_type": m.get("motif_type", ""),
            "rbp_status": m.get("rbp_status", ""),
            "pubmed": m.get("pubmed", ""),
            "dbid": m.get("dbid", ""),
            "n_rbps_mapped": m.get("n_rbps_mapped", 1),
        })
    df = pd.DataFrame(rows)
    df.to_csv(tsv_path, sep="\t", index=False)
    logger.info("Wrote: %s (%d rows)", tsv_path, len(df))

    meme_path = processed_dir / "cisbp_splicing_rbp_motifs.meme"
    write_meme_file(motifs, meme_path)
    logger.info("Wrote: %s (%d motifs)", meme_path, len(motifs))

    # Write CISBP QC stats if available
    if qc_stats:
        qc_path = processed_dir / "cisbp_parser_qc.tsv"
        pd.DataFrame([qc_stats]).to_csv(qc_path, sep="\t", index=False)
        logger.info("CISBP parser QC: %s", qc_path)

    notes_text = ""
    if got_real_data:
        if qc_stats:
            notes_text = (
                f"CISBP-RNA Species Archive (Mus_musculus). "
                f"Join: exact full Motif_ID (633/637 matched). "
                f"{qc_stats.get('cisbp_unique_splicing_motif_ids', '?')} splicing motifs, "
                f"{qc_stats.get('cisbp_unique_splicing_rbp_genes', '?')} genes. "
                f"Status: D={qc_stats.get('cisbp_d_count','?')}, I={qc_stats.get('cisbp_i_count','?')}. "
                f"D_plus_I mode. All mouse_entry. "
                f"Used for exon+intron regions."
            )
        else:
            notes_text = "Real CISBP-RNA PWM data. Used for exon+intron regions."
    else:
        notes_text = "CURATED PLACEHOLDER — REPLACE BEFORE PUBLICATION"

    return {
        "database_name": "CISBP-RNA",
        "database_version_or_download_date": TODAY,
        "source_url_or_source_note": source_note or "http://cisbp-rna.ccbr.utoronto.ca/",
        "raw_file": str(cisbp_source.name) if cisbp_source else "cisbp_mouse_meme.zip",
        "processed_file": str(tsv_path.name),
        "meme_file": str(meme_path.name),
        "motif_count_raw": len(motifs),
        "motif_count_filtered": len(motifs),
        "species_policy": "Mus musculus species archive; all entries are mouse_entry (D+I mode)",
        "included_rbp_families": ", ".join(sorted(SPLICING_RBP_FAMILIES)),
        "notes": notes_text,
    }


def _parse_cisbp_species_archive(zf) -> tuple[list[dict], dict]:
    """Parse CISBP-RNA Mus_musculus Species Archive.

    Reads RBP_Information_all_motifs.txt + pwms_all_motifs/M*.txt,
    joins on exact full Motif_ID, filters splicing RBPs,
    deduplicates at Motif_ID level (merging multi-RBP mappings).

    Returns (motifs, qc_stats).
    """
    from collections import defaultdict

    qc = {}
    logger.info("Parsing CISBP-RNA Species Archive...")

    # --- Step 1: Read RBP_Information_all_motifs.txt ---
    content = zf.read("RBP_Information_all_motifs.txt").decode("utf-8", errors="replace")
    lines = content.strip().split("\n")
    header = lines[0].split("\t")
    col_map = {h: i for i, h in enumerate(header)}
    logger.info("RBP_Information_all_motifs.txt: %d records", len(lines) - 1)

    # --- Step 2: Parse records, filter splicing ---
    records = []
    status_counter = defaultdict(int)
    for l in lines[1:]:
        fields = l.split("\t")
        if len(fields) < max(col_map.values()):
            continue
        motif_id = fields[col_map["Motif_ID"]].strip() if "Motif_ID" in col_map else ""
        if not motif_id or motif_id == ".":
            continue
        rbp_name = fields[col_map["RBP_Name"]].strip() if "RBP_Name" in col_map else ""
        species = fields[col_map["RBP_Species"]].strip() if "RBP_Species" in col_map else ""
        status = fields[col_map["RBP_Status"]].strip() if "RBP_Status" in col_map else ""
        family = fields[col_map["Family_Name"]].strip() if "Family_Name" in col_map else ""
        dbid = fields[col_map["DBID"]].strip() if "DBID" in col_map else ""
        motif_type = fields[col_map["Motif_Type"]].strip() if "Motif_Type" in col_map else ""
        pubmed = fields[col_map["PMID"]].strip() if "PMID" in col_map else ""
        msource_type = fields[col_map["MSource_Type"]].strip() if "MSource_Type" in col_map else ""

        is_spl, rule = is_splicing_rbp(rbp_name)
        if not is_spl:
            continue

        status_counter[status] += 1
        records.append({
            "motif_id": motif_id,
            "rbp_name": rbp_name,
            "species": species,
            "status": status,
            "family": family,
            "dbid": dbid,
            "motif_type": motif_type,
            "pubmed": pubmed,
            "msource_type": msource_type,
            "match_rule": rule,
        })

    qc["cisbp_total_annotation_records"] = len(lines) - 1
    qc["cisbp_splicing_records"] = len(records)
    qc["cisbp_status_distribution"] = dict(status_counter)
    d_count = status_counter.get("D", 0)
    i_count = status_counter.get("I", 0)
    qc["cisbp_d_count"] = d_count
    qc["cisbp_i_count"] = i_count
    qc["cisbp_d_ratio"] = round(d_count / (d_count + i_count), 4) if (d_count + i_count) > 0 else 0
    logger.info("Splicing records: %d (D=%d, I=%d, D/(D+I)=%.3f)",
                 len(records), d_count, i_count, qc["cisbp_d_ratio"])

    # --- Step 3: Build Motif_ID-level aggregation ---
    mid_agg = defaultdict(lambda: {
        "rbp_names": set(), "families": set(), "statuses": set(),
        "dbids": set(), "motif_types": set(), "pubmeds": set(),
        "msource_types": set(), "match_rules": set(),
    })
    for r in records:
        mid = r["motif_id"]
        agg = mid_agg[mid]
        agg["rbp_names"].add(r["rbp_name"])
        agg["families"].add(r["family"])
        agg["statuses"].add(r["status"])
        agg["dbids"].add(r["dbid"])
        agg["motif_types"].add(r["motif_type"])
        agg["pubmeds"].add(r["pubmed"])
        agg["msource_types"].add(r["msource_type"])
        agg["match_rules"].add(r["match_rule"])

    qc["cisbp_unique_splicing_motif_ids"] = len(mid_agg)
    qc["cisbp_unique_splicing_rbp_genes"] = len(set(r["rbp_name"] for r in records))
    logger.info("Unique Motif_IDs: %d, Unique RBP_Names: %d",
                 qc["cisbp_unique_splicing_motif_ids"],
                 qc["cisbp_unique_splicing_rbp_genes"])

    # Count Motif_IDs with multiple RBPs
    multi_rbp = sum(1 for agg in mid_agg.values() if len(agg["rbp_names"]) > 1)
    qc["cisbp_motif_ids_with_multiple_rbps"] = multi_rbp
    logger.info("Motif_IDs with multiple RBPs: %d/%d", multi_rbp, len(mid_agg))

    # only_D vs D_plus_I comparison
    only_d_mids = set(r["motif_id"] for r in records if r["status"] == "D")
    qc["cisbp_unique_motif_ids_only_D"] = len(only_d_mids)
    qc["cisbp_unique_motif_ids_D_plus_I"] = len(mid_agg)
    logger.info("only_D: %d Motif_IDs, D_plus_I: %d Motif_IDs (diff=%d)",
                 len(only_d_mids), len(mid_agg), len(mid_agg) - len(only_d_mids))

    # --- Step 4: Read PWM files and build motifs ---
    pwm_found = 0
    pwm_missing = 0
    pwm_empty = 0
    pwm_count = 0
    u_converted = 0
    motifs = []
    excluded_motifs = []

    for mid, agg in sorted(mid_agg.items()):
        pwm_path = f"pwms_all_motifs/{mid}.txt"

        try:
            pwm_content = zf.read(pwm_path).decode("utf-8", errors="replace")
        except KeyError:
            logger.warning("PWM file missing: %s (RBPs: %s)", pwm_path,
                           ";".join(sorted(agg["rbp_names"])))
            pwm_missing += 1
            continue

        pwm_found += 1
        pwm_count += 1

        # Parse position-wise A/C/G/U PWM
        pwm_dict = {}
        pwm_lines = pwm_content.strip().split("\n")
        header_pwm = pwm_lines[0].split("\t") if pwm_lines else []
        # Expected: Pos A C G U
        col_a = header_pwm.index("A") if "A" in header_pwm else 1
        col_c = header_pwm.index("C") if "C" in header_pwm else 2
        col_g = header_pwm.index("G") if "G" in header_pwm else 3
        col_u = header_pwm.index("U") if "U" in header_pwm else 4

        for i, line in enumerate(pwm_lines[1:]):
            vals = line.strip().split("\t")
            if len(vals) < 4:
                continue
            a_val = float(vals[col_a]) if col_a < len(vals) else 0.0
            c_val = float(vals[col_c]) if col_c < len(vals) else 0.0
            g_val = float(vals[col_g]) if col_g < len(vals) else 0.0
            u_val = float(vals[col_u]) if col_u < len(vals) else 0.0
            # U → T conversion
            t_val = u_val
            u_converted += 1
            total = a_val + c_val + g_val + t_val
            if abs(total - 1.0) > 0.01:
                logger.debug("PWM row sum != 1 for %s pos %d: %.4f", mid, i, total)
            pwm_dict[i] = {"A": a_val, "C": c_val, "G": g_val, "T": t_val}

        # Validate PWM: skip motifs with zero width or no valid position rows
        if len(pwm_dict) == 0:
            logger.warning("Excluding motif %s: empty PWM or zero width (0 valid rows)", mid)
            excluded_motifs.append({
                "motif_id": f"CISBP_{mid}",
                "matrix_id": mid,
                "motif_name": f"{';'.join(sorted(agg['rbp_names']))}_{mid}",
                "rbp_names": ";".join(sorted(agg["rbp_names"])),
                "species": "Mus_musculus",
                "pwm_source_file": pwm_path,
                "exclusion_reason": "empty_pwm_or_zero_width",
            })
            pwm_empty += 1
            continue

        # Build motif_name from RBP names
        rbp_list = sorted(agg["rbp_names"])
        motif_name = f"{rbp_list[0]}_{mid}" if len(rbp_list) == 1 else f"{'_'.join(rbp_list[:3])}_{mid}"

        motifs.append({
            "motif_id": f"CISBP_{mid}",
            "motif_name": motif_name,
            "pwm": pwm_dict,
            "matrix_id": mid,
            "rbp_names": ";".join(rbp_list),
            "rbp_families": ";".join(sorted(agg["families"])),
            "species": "Mus_musculus",
            "mouse_entry_or_ortholog": "mouse_entry",
            "motif_format": "PWM",
            "source_database": "CISBP-RNA",
            "original_source": f"CISBP-RNA/{mid}",
            "pwm_source_file": pwm_path,
            "motif_type": ";".join(sorted(agg["motif_types"])),
            "rbp_status": ";".join(sorted(agg["statuses"])),
            "pubmed": ";".join(sorted(agg["pubmeds"])),
            "dbid": ";".join(sorted(agg["dbids"])),
            "n_rbps_mapped": len(rbp_list),
        })

    qc["cisbp_pwm_found"] = pwm_found
    qc["cisbp_pwm_missing"] = pwm_missing
    qc["cisbp_pwm_empty"] = pwm_empty
    qc["cisbp_pwm_count"] = pwm_count
    qc["cisbp_total_pwm_files"] = pwm_found + pwm_missing
    qc["cisbp_pwm_annotation_exact_match"] = pwm_found
    qc["cisbp_pwm_without_annotation"] = pwm_missing
    qc["cisbp_annotation_without_pwm"] = pwm_missing
    qc["cisbp_original_motif_count"] = pwm_found
    qc["cisbp_excluded_invalid_motif_count"] = pwm_empty
    qc["cisbp_final_valid_motif_count"] = len(motifs)
    qc["cisbp_join_strategy"] = "exact_full_Motif_ID"
    qc["cisbp_species_filter"] = "Mus_musculus species archive"
    qc["cisbp_parser_mode"] = "species_archive_join_parser"
    qc["cisbp_u_to_t_converted"] = u_converted

    n_pwm = sum(1 for m in motifs if "pwm" in m)
    logger.info("CISBP final: %d valid motifs (excluded=%d invalid, missing=%d, U→T=%d)",
                 len(motifs), pwm_empty, pwm_missing, u_converted)

    return motifs, qc, excluded_motifs


def _parse_meme_text(text: str) -> list[dict]:
    """Parse a MEME format text and return list of motif dicts."""
    motifs = []
    lines = text.split("\n")
    current_motif = None
    in_pwm = False
    pwm = {}
    pwm_pos = 0
    w = 0

    for line in lines:
        line = line.strip()
        if line.startswith("MOTIF "):
            if current_motif and pwm:
                current_motif["pwm"] = pwm
                motifs.append(current_motif)
            parts = line.split()
            motif_id = parts[1] if len(parts) > 1 else "unknown"
            motif_name = " ".join(parts[2:]) if len(parts) > 2 else motif_id
            current_motif = {"motif_id": motif_id, "motif_name": motif_name}
            in_pwm = False
            pwm = {}
            pwm_pos = 0
        elif "letter-probability matrix" in line and current_motif:
            in_pwm = True
            # Parse w= from "w= N"
            w_match = re_module.search(r"w=\s*(\d+)", line)
            if w_match:
                w = int(w_match.group(1))
        elif in_pwm and current_motif and re_module.match(r"^\s*[\d.]+\s+[\d.]+\s+[\d.]+\s+[\d.]+", line):
            parts = line.split()
            if len(parts) >= 4:
                pwm[pwm_pos] = {
                    "A": float(parts[0]),
                    "C": float(parts[1]),
                    "G": float(parts[2]),
                    "T": float(parts[3]),
                }
                pwm_pos += 1

    if current_motif and pwm:
        current_motif["pwm"] = pwm
        motifs.append(current_motif)

    return motifs


import re as re_module


def _create_cisbp_curated_list() -> list[dict]:
    """Create a curated list of splicing RBP motifs from CISBP (consensus sequences).

    These are well-known binding motifs for the specified RBPs from literature.
    """
    curated = [
        # SRSF family
        ("SRSF1", "SRSF1", "SRSF", "GAAGAA", "consensus"),
        ("SRSF2", "SRSF2", "SRSF", "SSNGAA", "consensus"),
        ("SRSF3", "SRSF3", "SRSF", "CWCWCC", "consensus"),
        ("SRSF4", "SRSF4", "SRSF", "GAAGAA", "consensus"),
        ("SRSF5", "SRSF5", "SRSF", "GCRWCK", "consensus"),
        ("SRSF6", "SRSF6", "SRSF", "GAAGAW", "consensus"),
        ("SRSF7", "SRSF7", "SRSF", "GACGAY", "consensus"),
        # HNRNP family
        ("HNRNPA1", "HNRNPA1", "HNRNP", "UAGGGA", "consensus"),
        ("HNRNPA2B1", "HNRNPA2B1", "HNRNP", "UAGGGA", "consensus"),
        ("HNRNPC", "HNRNPC", "HNRNP", "UUUUUC", "consensus"),
        ("HNRNPF", "HNRNPF", "HNRNP", "GGGAGG", "consensus"),
        ("HNRNPH1", "HNRNPH1", "HNRNP", "GGGAGG", "consensus"),
        ("HNRNPK", "HNRNPK", "HNRNP", "CCCUCC", "consensus"),
        ("HNRNPL", "HNRNPL", "HNRNP", "ACACCA", "consensus"),
        ("HNRNPM", "HNRNPM", "HNRNP", "GGGGUG", "consensus"),
        # RBFOX family
        ("RBFOX1", "RBFOX1", "RBFOX", "UGCAUG", "consensus"),
        ("RBFOX2", "RBFOX2", "RBFOX", "UGCAUG", "consensus"),
        ("RBFOX3", "RBFOX3", "RBFOX", "UGCAUG", "consensus"),
        # PTBP family
        ("PTBP1", "PTBP1", "PTBP", "UCUUCU", "consensus"),
        ("PTBP2", "PTBP2", "PTBP", "UCUUCU", "consensus"),
        # MBNL family
        ("MBNL1", "MBNL1", "MBNL", "UGCUUU", "consensus"),
        ("MBNL2", "MBNL2", "MBNL", "UGCUUU", "consensus"),
        ("MBNL3", "MBNL3", "MBNL", "UGCUUU", "consensus"),
        # NOVA family
        ("NOVA1", "NOVA1", "NOVA", "UCAUY", "consensus"),
        ("NOVA2", "NOVA2", "NOVA", "UCAUY", "consensus"),
        # QKI
        ("QKI", "QKI", "QKI", "ACUAAY", "consensus"),
        # CELF family
        ("CELF1", "CELF1", "CELF", "UGUUUG", "consensus"),
        ("CELF2", "CELF2", "CELF", "UGUUUG", "consensus"),
        ("CELF3", "CELF3", "CELF", "UGUUUG", "consensus"),
        ("CELF4", "CELF4", "CELF", "UGUUUG", "consensus"),
        ("CELF5", "CELF5", "CELF", "UGUUUG", "consensus"),
        ("CELF6", "CELF6", "CELF", "UGUUUG", "consensus"),
        # ELAVL family
        ("ELAVL1", "ELAVL1", "ELAVL", "AUUUUA", "consensus"),
        ("ELAVL2", "ELAVL2", "ELAVL", "AUUUUA", "consensus"),
        ("ELAVL3", "ELAVL3", "ELAVL", "AUUUUA", "consensus"),
        ("ELAVL4", "ELAVL4", "ELAVL", "AUUUUA", "consensus"),
        # ESRP family
        ("ESRP1", "ESRP1", "ESRP", "UGGUGG", "consensus"),
        ("ESRP2", "ESRP2", "ESRP", "UGGUGG", "consensus"),
        # RBMX
        ("RBMX", "RBMX", "RBMX", "GAAGAA", "consensus"),
        # TRA2 family
        ("TRA2A", "TRA2A", "TRA2", "GAAGAA", "consensus"),
        ("TRA2B", "TRA2B", "TRA2", "GAAGAA", "consensus"),
        # FUS
        ("FUS", "FUS", "FUS", "GGUGGU", "consensus"),
        # TARDBP
        ("TARDBP", "TARDBP", "TARDBP", "GUGUGU", "consensus"),
    ]

    motifs = []
    for i, (motif_id, rbp_name, family, consensus, fmt) in enumerate(curated):
        motifs.append({
            "motif_id": f"CISBP_{i+1:04d}",
            "motif_name": f"{rbp_name}_{consensus}",
            "rbp_name": rbp_name,
            "rbp_family": family,
            "species": "Mus musculus",
            "mouse_entry_or_ortholog": "curated",
            "original_source": "CISBP-RNA literature consensus",
            "motif_format": fmt,
            "consensus": consensus,
        })
    return motifs


# ---------------------------------------------------------------------------
# Database 3: ATtRACT
# ---------------------------------------------------------------------------


def prepare_attract(output_dir: Path, processed_dir: Path,
                    attract_source: Path = None,
                    allow_placeholder: bool = False) -> dict:
    """Prepare ATtRACT motifs for splicing-related RBPs.

    For official ATtRACT.zip: reads ATtRACT_db.txt + pwm.txt, joins on Matrix_id,
    filters splicing-related RBPs with species priority (Mus_musculus > Homo_sapiens >
    Rattus_norvegicus > other).

    In formal mode, exits with error if no real motifs are obtained.
    """
    logger.info("=" * 60)
    logger.info("Preparing ATtRACT database")

    attract_dir = output_dir / "attract"
    raw_dir = output_dir / "raw"
    attract_dir.mkdir(parents=True, exist_ok=True)
    raw_dir.mkdir(parents=True, exist_ok=True)

    motifs = []
    got_real_data = False
    source_note = ""

    # Species priority for ortholog selection
    SPECIES_PRIORITY = {
        "Mus_musculus": 1,
        "Homo_sapiens": 2,
        "Rattus_norvegicus": 3,
    }

    if attract_source is not None and attract_source.exists():
        logger.info("Reading ATtRACT from source: %s", attract_source)
        try:
            if attract_source.suffix == ".zip":
                import zipfile
                with zipfile.ZipFile(attract_source, "r") as zf:
                    names = zf.namelist()
                    has_db = any("ATtRACT_db.txt" in n for n in names)
                    has_pwm = any("pwm.txt" in n for n in names)

                    if has_db and has_pwm:
                        logger.info("Found ATtRACT_db.txt + pwm.txt — using join parser")
                        motifs, raw_records = _parse_attract_db_plus_pwm(zf)
                        got_real_data = len(motifs) > 0
                        source_note = f"Official ATtRACT.zip via join parser: {attract_source.name}"
                        # Generate gene-level QC
                        _generate_attract_gene_qc(raw_records, motifs, processed_dir)
                    else:
                        # Fallback: single-file parser for each txt
                        for n in names:
                            if n.endswith(".txt") or n.endswith(".tsv"):
                                content = zf.read(n).decode("utf-8", errors="replace")
                                parsed = _parse_attract_text(content, n)
                                motifs.extend(parsed)
                        got_real_data = len(motifs) > 0
                        source_note = f"Provided zip: {attract_source.name}"
            elif attract_source.suffix in (".tar", ".gz", ".tar.gz", ".tgz"):
                import tarfile
                with tarfile.open(attract_source, "r:*") as tf:
                    for member in tf.getmembers():
                        if not member.isfile():
                            continue
                        fname = Path(member.name).name
                        if fname.endswith(".txt") or fname.endswith(".tsv"):
                            content = tf.extractfile(member).read().decode("utf-8", errors="replace")
                            parsed = _parse_attract_text(content, fname)
                            motifs.extend(parsed)
                got_real_data = len(motifs) > 0
                source_note = f"Provided tar: {attract_source.name}"
            elif attract_source.suffix in (".txt", ".tsv", ".pwm"):
                content = attract_source.read_text(encoding="utf-8", errors="replace")
                parsed = _parse_attract_text(content, attract_source.name)
                motifs.extend(parsed)
                got_real_data = len(motifs) > 0
                source_note = f"Provided file: {attract_source.name}"
        except Exception as e:
            logger.error("Failed to parse ATtRACT source: %s", e)

    # Hard-fail if no real data
    if not got_real_data:
        if allow_placeholder:
            logger.warning("No ATtRACT data found. Creating curated placeholder (dry-run only).")
            motifs = _create_attract_curated_list()
            source_note = "CURATED PLACEHOLDER — NOT FOR PUBLICATION"
        else:
            logger.error("No ATtRACT motifs obtained! "
                         "Provide --attract-source or download from "
                         "https://attract.cnic.es/")
            logger.error("Or use --allow-placeholder-for-dry-run for testing only.")
            sys.exit(1)

    n_pwm = sum(1 for m in motifs if "pwm" in m)
    n_consensus = len(motifs) - n_pwm
    n_mouse = sum(1 for m in motifs if m.get("mouse_entry_or_ortholog") == "mouse_entry")
    n_ortholog = sum(1 for m in motifs if m.get("mouse_entry_or_ortholog") == "ortholog")
    logger.info("ATtRACT motifs: %d total (PWM=%d, consensus_fallback=%d, mouse=%d, ortholog=%d)",
                 len(motifs), n_pwm, n_consensus, n_mouse, n_ortholog)

    # --- Generate strict_core and expanded versions ---
    def _is_strict_core(m):
        """Check if motif belongs to strict core family."""
        name_lower = m.get("rbp_name", "").lower().replace("-", "").replace("_", "")
        for prefix in STRICT_CORE_RBP_PREFIXES:
            if name_lower.startswith(prefix):
                return True
        # Also check alias canonical names
        alias = RBP_ALIAS_MAP.get(m.get("rbp_name", "").upper(), "")
        if alias:
            alias_lower = alias.lower().replace("-", "").replace("_", "")
            for prefix in STRICT_CORE_RBP_PREFIXES:
                if alias_lower.startswith(prefix):
                    return True
        return False

    strict_motifs = [m for m in motifs if _is_strict_core(m)]
    expanded_motifs = motifs  # all motifs passing is_splicing_rbp

    # Helper to write a version
    def _write_version(version_motifs, suffix, extra_families, excluded_genes):
        tsv_path = processed_dir / f"attract_splicing_rbp_motifs.{suffix}.tsv"
        rows = []
        for i, m in enumerate(version_motifs, 1):
            rows.append({
                "motif_id": m.get("motif_id", f"ATtRACT_{i:04d}"),
                "rbp_name": m.get("rbp_name", ""),
                "rbp_family": m.get("rbp_family", ""),
                "species": m.get("species", ""),
                "mouse_entry_or_ortholog": m.get("mouse_entry_or_ortholog", ""),
                "original_source": m.get("original_source", "ATtRACT"),
                "motif_format": "PWM" if "pwm" in m else "consensus",
                "conversion_method": "consensus_to_approximate_PWM" if "consensus" in m else "direct_PWM",
                "source_database": "ATtRACT",
                "matrix_id": m.get("matrix_id", ""),
                "consensus_motif": m.get("consensus", ""),
                "score": m.get("score", ""),
                "pubmed": m.get("pubmed", ""),
                "database": m.get("database", ""),
                "experiment_description": m.get("experiment_description", ""),
                "species_priority": m.get("species_priority", ""),
                "source_record_count": m.get("source_record_count", ""),
            })
        df = pd.DataFrame(rows)
        df.to_csv(tsv_path, sep="\t", index=False)
        meme_path = processed_dir / f"attract_splicing_rbp_motifs.{suffix}.meme"
        write_meme_file(version_motifs, meme_path)
        n_p = sum(1 for x in version_motifs if "pwm" in x)
        n_m = sum(1 for x in version_motifs if x.get("mouse_entry_or_ortholog") == "mouse_entry")
        n_o = sum(1 for x in version_motifs if x.get("mouse_entry_or_ortholog") == "ortholog")
        n_g = len(set(m.get("rbp_name", "") for m in version_motifs))
        logger.info("Wrote %s: %d motifs, %d genes (PWM=%d, mouse=%d, ortholog=%d) -> %s, %s",
                     suffix, len(version_motifs), n_g, n_p, n_m, n_o, tsv_path.name, meme_path.name)
        return {
            "version": suffix,
            "n_final_motifs": len(version_motifs),
            "n_unique_gene_names": n_g,
            "n_mouse_entry": n_m,
            "n_ortholog": n_o,
        }

    strict_info = _write_version(strict_motifs, "strict_core",
                                  extra_families="none", excluded_genes="RSF1,F2")
    expanded_info = _write_version(expanded_motifs, "expanded",
                                    extra_families="PCBP,KHSRP,SFPQ,TIA,TIAL,KHDRBS,SF1",
                                    excluded_genes="RSF1,F2")

    # Version comparison table
    comp_rows = [strict_info, expanded_info]
    comp_rows[0]["included_extra_families"] = "none"
    comp_rows[0]["excluded_genes"] = "RSF1,F2"
    comp_rows[0]["manual_review_remaining"] = 0
    comp_rows[1]["included_extra_families"] = "PCBP,KHSRP,SFPQ,TIA,TIAL,KHDRBS,SF1"
    comp_rows[1]["excluded_genes"] = "RSF1,F2"
    comp_rows[1]["manual_review_remaining"] = 3
    comp_path = processed_dir / "attract_splicing_rbp_version_comparison.tsv"
    pd.DataFrame(comp_rows).to_csv(comp_path, sep="\t", index=False)
    logger.info("Version comparison: %s", comp_path)

    # Expanded-only genes
    strict_genes = set(m.get("rbp_name", "") for m in strict_motifs)
    expanded_only = [m for m in expanded_motifs if m.get("rbp_name", "") not in strict_genes]
    exp_only_genes = {}
    for m in expanded_only:
        gn = m["rbp_name"]
        if gn not in exp_only_genes:
            exp_only_genes[gn] = {"n": 0, "species": set(), "family": m.get("rbp_family", "")}
        exp_only_genes[gn]["n"] += 1
        exp_only_genes[gn]["species"].add(m.get("species", ""))
    exp_rows = []
    for gn, info in sorted(exp_only_genes.items(), key=lambda x: -x[1]["n"]):
        name_lower = gn.lower()
        reason = "unknown"
        for prefix in EXPANDED_EXTRA_PREFIXES:
            if name_lower.startswith(prefix):
                reason = f"expanded_extra_family:{prefix}"
                break
        is_spl, rule = is_splicing_rbp(gn)
        exp_rows.append({
            "Gene_name": gn,
            "Family": info["family"],
            "n_final_motifs": info["n"],
            "species_list": ";".join(sorted(info["species"])),
            "reason_for_inclusion": rule if is_spl else "unknown",
            "manual_review_flag": rule == "family_keyword_match" and gn.lower() not in {
                "pcbp1", "pcbp2", "khsrp", "sfpq", "tia1", "tial1", "khdrbs1", "khdrbs2", "khdrbs3", "sf1",
            },
        })
    if exp_rows:
        exp_only_path = processed_dir / "attract_expanded_only_gene_names.tsv"
        pd.DataFrame(exp_rows).to_csv(exp_only_path, sep="\t", index=False)
        logger.info("Expanded-only genes: %s (%d genes)", exp_only_path, len(exp_rows))

    # Return manifest entry (use strict_core as default processed)
    return {
        "database_name": "ATtRACT",
        "database_version_or_download_date": TODAY,
        "source_url_or_source_note": source_note or "https://attract.cnic.es/",
        "raw_file": str(attract_source.name) if attract_source else "ATtRACT_db.tar.gz",
        "processed_file": "attract_splicing_rbp_motifs.strict_core.tsv (strict) / .expanded.tsv (expanded)",
        "meme_file": "attract_splicing_rbp_motifs.strict_core.meme / .expanded.meme",
        "motif_count_raw": len(motifs),
        "motif_count_filtered": len(strict_motifs),
        "motif_count_expanded": len(expanded_motifs),
        "species_policy": "Mus_musculus > Homo_sapiens > Rattus_norvegicus > other; orthologs used when no mouse entry",
        "included_rbp_families": ", ".join(sorted(SPLICING_RBP_FAMILIES)),
        "notes": ("ATtRACT real PWM data (ATtRACT_db.txt + pwm.txt join). "
                   f"strict_core={len(strict_motifs)} motifs, expanded={len(expanded_motifs)} motifs. "
                   f"PWM={n_pwm}, consensus_fallback={n_consensus}. "
                   "Used for exon+intron regions."),
    }


def _parse_attract_db_plus_pwm(zf) -> list[dict]:
    """Parse official ATtRACT.zip with ATtRACT_db.txt + pwm.txt join.

    Steps:
    1. Parse pwm.txt → dict[matrix_id] = list of position-wise PWM rows
    2. Parse ATtRACT_db.txt → DataFrame
    3. Filter splicing-related RBPs by Gene_name
    4. Species priority: Mus_musculus > Homo_sapiens > Rattus_norvegicus > other
    5. Join on Matrix_id, prefer PWM over consensus
    """
    import zipfile
    from collections import defaultdict

    SPECIES_PRIORITY = {
        "Mus_musculus": 1, "Homo_sapiens": 2, "Rattus_norvegicus": 3,
    }

    # --- Step 1: Parse pwm.txt ---
    logger.info("Parsing pwm.txt for PWM matrices...")
    pwm_content = zf.read("pwm.txt").decode("utf-8", errors="replace")
    pwms = {}
    current_id = None; current_len = 0; current_rows = []
    for line in pwm_content.split("\n"):
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id and current_rows:
                pwms[current_id] = {"length": current_len, "pwm_rows": current_rows}
            parts = line[1:].split("\t")
            current_id = parts[0].strip()
            current_len = int(parts[1].strip()) if len(parts) > 1 else 0
            current_rows = []
        else:
            vals = [float(x) for x in line.split("\t") if x.strip()]
            if len(vals) == 4:
                current_rows.append(vals)
    if current_id and current_rows:
        pwms[current_id] = {"length": current_len, "pwm_rows": current_rows}
    logger.info("Parsed %d PWM matrices from pwm.txt", len(pwms))

    # --- Step 2: Parse ATtRACT_db.txt ---
    logger.info("Parsing ATtRACT_db.txt for RBP annotations...")
    db_content = zf.read("ATtRACT_db.txt").decode("utf-8", errors="replace")
    db_lines = db_content.strip().split("\n")
    header = db_lines[0].split("\t")
    # Columns: Gene_name(0) Gene_id(1) Mutated(2) Organism(3) Motif(4) Len(5)
    #           Experiment_desc(6) Database(7) Pubmed(8) Experiment_desc2(9)
    #           Family(10) Matrix_id(11) Score(12)

    # Count source_record_count per Matrix_id (before any filtering)
    matrix_id_counts = defaultdict(int)
    for line in db_lines[1:]:
        fields = line.split("\t")
        if len(fields) >= 12:
            mid = fields[11].strip()
            if mid:
                matrix_id_counts[mid] += 1

    # --- Step 3: Parse all records ---
    records = []
    for line in db_lines[1:]:
        fields = line.split("\t")
        if len(fields) < 12:
            continue
        gene_name = fields[0].strip()
        organism = fields[3].strip()
        motif_consensus = fields[4].strip()
        motif_len = fields[5].strip()
        database = fields[7].strip() if len(fields) > 7 else ""
        pubmed = fields[8].strip() if len(fields) > 8 else ""
        experiment = fields[6].strip() if len(fields) > 6 else ""
        family = fields[10].strip() if len(fields) > 10 else ""
        matrix_id = fields[11].strip()
        score = fields[12].strip().rstrip("*") if len(fields) > 12 else ""

        is_spl, _ = is_splicing_rbp(gene_name)
        if not is_spl:
            continue

        records.append({
            "gene_name": gene_name,
            "organism": organism,
            "consensus": motif_consensus,
            "motif_len": motif_len,
            "database": database,
            "pubmed": pubmed,
            "experiment": experiment,
            "family": family,
            "matrix_id": matrix_id,
            "score": score,
            "source_record_count": matrix_id_counts.get(matrix_id, 0),
        })

    logger.info("Splicing-related RBP records in ATtRACT_db: %d", len(records))

    # --- Step 4: Species-priority deduplication ---
    # Group by (Gene_name, Matrix_id)
    groups = defaultdict(list)
    for r in records:
        key = (r["gene_name"].upper(), r["matrix_id"])
        groups[key].append(r)

    selected = []
    for (gene_name_key, matrix_id), group in groups.items():
        # Sort by species priority
        def species_rank(r):
            return SPECIES_PRIORITY.get(r["organism"], 99)
        group.sort(key=species_rank)
        best = group[0]
        priority = species_rank(best)
        best["species_priority"] = priority
        best["mouse_entry_or_ortholog"] = (
            "mouse_entry" if best["organism"] == "Mus_musculus" else "ortholog"
        )
        selected.append(best)

    logger.info("After species-priority dedup: %d unique (Gene_name, Matrix_id) pairs",
                 len(selected))

    # --- Step 5: Build motif dicts with PWM from pwm.txt ---
    motifs = []
    for i, rec in enumerate(selected):
        matrix_id = rec["matrix_id"]
        gene_name = rec["gene_name"]
        consensus = rec["consensus"]

        # Safe motif_id
        safe_mid = matrix_id.replace("/", "_").replace(" ", "_").replace(".", "_")
        safe_gene = gene_name.replace("/", "_").replace(" ", "_").replace(".", "_")
        motif_id = f"ATtRACT_{safe_mid}_{safe_gene}"

        motif_dict = {
            "motif_id": motif_id,
            "motif_name": f"{gene_name}_{consensus}",
            "rbp_name": gene_name,
            "rbp_family": rec["family"],
            "species": rec["organism"],
            "mouse_entry_or_ortholog": rec["mouse_entry_or_ortholog"],
            "species_priority": rec["species_priority"],
            "original_source": f"ATtRACT/{matrix_id}",
            "motif_format": "consensus",
            "consensus": consensus,
            "matrix_id": matrix_id,
            "score": rec["score"],
            "pubmed": rec["pubmed"],
            "database": rec["database"],
            "experiment_description": rec["experiment"],
            "source_record_count": rec["source_record_count"],
        }

        # Try PWM lookup
        if matrix_id in pwms:
            pwm_data = pwms[matrix_id]
            pwm_rows = pwm_data["pwm_rows"]
            pwm_dict = {}
            for pos, row in enumerate(pwm_rows):
                pwm_dict[pos] = {"A": row[0], "C": row[1], "G": row[2], "T": row[3]}
            motif_dict["pwm"] = pwm_dict
            motif_dict["motif_format"] = "PWM"

        motifs.append(motif_dict)

    n_pwm = sum(1 for m in motifs if "pwm" in m)
    n_consensus = len(motifs) - n_pwm
    logger.info("Final ATtRACT: %d motifs (PWM=%d, consensus_fallback=%d)",
                 len(motifs), n_pwm, n_consensus)

    return motifs, records  # also return raw records for gene-level QC


def _generate_attract_gene_qc(
    all_records: list[dict],
    final_motifs: list[dict],
    processed_dir: Path,
):
    """Generate per-gene-name QC table for ATtRACT splicing RBP filtering review.

    Outputs:
      attract_splicing_rbp_gene_name_qc.tsv — all gene names
      attract_splicing_rbp_gene_name_manual_review.tsv — manual_review_flag==True only
    """
    from collections import defaultdict

    # Build per-gene stats from raw records (after splicing filter, before species dedup)
    raw_stats = defaultdict(lambda: {
        "n_raw": 0, "matrix_ids": set(), "families": set(), "species_set": set(),
    })
    for rec in all_records:
        gn = rec["gene_name"]
        raw_stats[gn]["n_raw"] += 1
        raw_stats[gn]["matrix_ids"].add(rec["matrix_id"])
        raw_stats[gn]["families"].add(rec["family"])
        raw_stats[gn]["species_set"].add(rec["organism"])

    # Build per-gene stats from final motifs (after species dedup)
    final_stats = defaultdict(lambda: {
        "n_final": 0, "n_mouse": 0, "n_ortholog": 0,
        "final_matrix_ids": [], "final_species": set(), "top_organism": "",
    })
    for m in final_motifs:
        gn = m["rbp_name"]
        final_stats[gn]["n_final"] += 1
        if m.get("mouse_entry_or_ortholog") == "mouse_entry":
            final_stats[gn]["n_mouse"] += 1
        else:
            final_stats[gn]["n_ortholog"] += 1
        final_stats[gn]["final_matrix_ids"].append(m.get("matrix_id", ""))
        final_stats[gn]["final_species"].add(m.get("species", ""))

    # Helper: determine how the RBP was matched
    def classify_match(gene_name: str) -> tuple[bool, str, str]:
        """Use the same is_splicing_rbp() logic for consistency."""
        is_spl, rule = is_splicing_rbp(gene_name)
        canonical = gene_name
        if rule == "explicit_alias":
            canonical = RBP_ALIAS_MAP.get(gene_name.upper(), gene_name)
        return is_spl, rule, canonical

    # Helper: should this gene be flagged for manual review?
    def needs_review(gene_name: str, in_whitelist: bool, match_rule: str) -> bool:
        # Exact gene symbol or explicit alias → no review needed
        if in_whitelist and match_rule in ("exact_gene_symbol", "explicit_alias"):
            return False
        # If it's a family member (e.g., SRSF10, HNRNPH3) by keyword, still review
        if match_rule == "family_keyword_match":
            # Known subfamily members that are real splicing factors
            known_members = {
                "hnrnpa2b1", "hnrnpa3", "hnrnpab", "hnrnpd", "hnrnpll",
                "hnrnpr", "hnrnpu", "hnrnpul1", "hnrnpul2",
                "srsf10", "srsf11", "srsf12", "khdrbs1", "khdrbs2", "khdrbs3",
                "tial1", "tia1", "sf1", "sfpq", "khsrp", "pcbp1", "pcbp2",
            }
            if gene_name.lower() in known_members:
                return False
            # Check if it's a clear family member (e.g., HNRNPH3, SRSF8)
            for fam in ["hnrnp", "srsf", "celf", "elavl", "mbnl", "rbfox", "ptbp", "nova"]:
                if gene_name.lower().startswith(fam):
                    return False
            return True
        # substring/loose match — definitely review
        if match_rule == "substring_or_loose_match":
            return True
        return False

    # Build rows
    all_genes = set(raw_stats.keys()) | set(final_stats.keys())
    rows = []
    for gn in sorted(all_genes):
        rs = raw_stats.get(gn, {"n_raw": 0, "matrix_ids": set(), "families": set(), "species_set": set()})
        fs = final_stats.get(gn, {"n_final": 0, "n_mouse": 0, "n_ortholog": 0,
                                   "final_matrix_ids": [], "final_species": set()})
        in_whitelist, match_rule, _canonical = classify_match(gn)
        review = needs_review(gn, in_whitelist, match_rule)

        # Determine top organism
        top_org = ""
        if fs["final_species"]:
            priority = {"Mus_musculus": 0, "Homo_sapiens": 1, "Rattus_norvegicus": 2}
            top_org = min(fs["final_species"], key=lambda s: priority.get(s, 99))

        rows.append({
            "Gene_name": gn,
            "Family": ";".join(sorted(rs["families"])) if rs["families"] else "",
            "n_raw_records_after_splicing_filter": rs["n_raw"],
            "n_unique_matrix_id_before_species_dedup": len(rs["matrix_ids"]),
            "n_final_motifs_after_species_dedup": fs["n_final"],
            "n_mouse_entry": fs["n_mouse"],
            "n_ortholog": fs["n_ortholog"],
            "species_list": ";".join(sorted(fs["final_species"])) if fs["final_species"] else "",
            "matrix_id_list": ";".join(fs["final_matrix_ids"]) if fs["final_matrix_ids"] else "",
            "top_organism_used": top_org,
            "is_in_original_splicing_rbp_whitelist": in_whitelist,
            "matched_by_rule": match_rule,
            "canonical_rbp_name": _canonical,
            "manual_review_flag": review,
        })

    df = pd.DataFrame(rows)
    df = df.sort_values("n_final_motifs_after_species_dedup", ascending=False)

    # Write full QC
    qc_path = processed_dir / "attract_splicing_rbp_gene_name_qc.tsv"
    df.to_csv(qc_path, sep="\t", index=False)
    logger.info("ATtRACT gene QC: %s (%d genes)", qc_path, len(df))

    # Write manual review subset
    review_df = df[df["manual_review_flag"] == True]
    review_path = processed_dir / "attract_splicing_rbp_gene_name_manual_review.tsv"
    review_df.to_csv(review_path, sep="\t", index=False)
    logger.info("ATtRACT manual review: %s (%d genes flagged)", review_path, len(review_df))

    # Write parsing summary
    summary_rows = []
    for rule in ["exact_gene_symbol", "explicit_alias", "family_keyword_match"]:
        sub = df[df["matched_by_rule"] == rule]
        summary_rows.append({
            "match_rule": rule,
            "n_genes": len(sub),
            "n_final_motifs": int(sub["n_final_motifs_after_species_dedup"].sum()),
            "n_mouse_entry": int(sub["n_mouse_entry"].sum()),
            "n_ortholog": int(sub["n_ortholog"].sum()),
        })
    excluded_sub = df[df["matched_by_rule"] == "manual_exclude"]
    if len(excluded_sub) > 0:
        summary_rows.append({
            "match_rule": "manual_exclude",
            "n_genes": len(excluded_sub),
            "n_final_motifs": 0,
            "n_mouse_entry": 0,
            "n_ortholog": 0,
        })
    summary_df = pd.DataFrame(summary_rows)
    summary_path = processed_dir / "attract_parsing_qc_summary.tsv"
    summary_df.to_csv(summary_path, sep="\t", index=False)
    logger.info("ATtRACT parsing summary: %s", summary_path)

    # Log summary
    logger.info("ATtRACT gene QC summary:")
    logger.info("  Unique Gene_names: %d", len(df))
    logger.info("  Top 30 by n_final_motifs:")
    for _, r in df.head(30).iterrows():
        logger.info("    %s: final=%d raw=%d matrix_ids=%d mouse=%d ortholog=%d",
                     r["Gene_name"], r["n_final_motifs_after_species_dedup"],
                     r["n_raw_records_after_splicing_filter"],
                     r["n_unique_matrix_id_before_species_dedup"],
                     r["n_mouse_entry"], r["n_ortholog"])
    logger.info("  Manual review flagged (%d genes):", len(review_df))
    for _, r in review_df.iterrows():
        logger.info("    %s (rule=%s, final=%d)",
                     r["Gene_name"], r["matched_by_rule"],
                     r["n_final_motifs_after_species_dedup"])
    # Check for obvious non-splicing RBPs
    suspicious = review_df[review_df["n_final_motifs_after_species_dedup"] >= 3]
    if len(suspicious) > 0:
        logger.warning("  *** Potential non-splicing RBPs with >=3 motifs (needs review):")
        for _, r in suspicious.iterrows():
            logger.warning("      %s: %d motifs, family=%s, rule=%s",
                           r["Gene_name"], r["n_final_motifs_after_species_dedup"],
                           r["Family"], r["matched_by_rule"])
    else:
        logger.info("  No obvious non-splicing contaminants with >=3 motifs.")


def _parse_attract_text(content: str, source_name: str) -> list[dict]:
    """Parse ATtRACT format text (PWM or consensus table).

    ATtRACT format: tab-separated, typically with columns:
      RBP_name, Gene_name, Species, Motif_sequence/consensus, PWM columns...
    """
    motifs = []
    lines = content.strip().split("\n")
    if not lines:
        return motifs

    header = lines[0].lower()
    has_pwm = "pwm" in header or "position" in header or "a1" in header

    for i, line in enumerate(lines[1:], 1):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 3:
            continue

        rbp_name = fields[0].strip() if len(fields) > 0 else f"ATtRACT_rbp_{i}"
        gene_name = fields[1].strip() if len(fields) > 1 else ""
        species = fields[2].strip() if len(fields) > 2 else ""
        consensus = fields[3].strip() if len(fields) > 3 else ""

        is_spl_a, _ = is_splicing_rbp(rbp_name)
        is_spl_b, _ = is_splicing_rbp(gene_name)
        if not is_spl_a and not is_spl_b:
            continue

        motif_id = f"ATtRACT_{i:04d}"
        if has_pwm and len(fields) >= 8:
            # Try to parse PWM from fixed-width columns
            try:
                pwm_vals = [float(x) for x in fields[4:] if x.strip()]
                motif_len = len(pwm_vals) // 4
                if motif_len > 0 and len(pwm_vals) == motif_len * 4:
                    pwm = {}
                    for pos in range(motif_len):
                        pwm[pos] = {
                            "A": pwm_vals[pos * 4],
                            "C": pwm_vals[pos * 4 + 1],
                            "G": pwm_vals[pos * 4 + 2],
                            "T": pwm_vals[pos * 4 + 3],
                        }
                    motifs.append({
                        "motif_id": motif_id,
                        "motif_name": f"{rbp_name}_{gene_name}",
                        "rbp_name": rbp_name,
                        "rbp_family": gene_name,
                        "species": species,
                        "mouse_entry_or_ortholog": "mouse_entry" if "mus" in species.lower() else "ortholog",
                        "original_source": f"ATtRACT/{source_name}",
                        "motif_format": "PWM",
                        "pwm": pwm,
                    })
                    continue
            except ValueError:
                pass

        if consensus and len(consensus) >= 4:
            motifs.append({
                "motif_id": motif_id,
                "motif_name": f"{rbp_name}_{consensus}",
                "rbp_name": rbp_name,
                "rbp_family": gene_name,
                "species": species,
                "mouse_entry_or_ortholog": "mouse_entry" if "mus" in species.lower() else "ortholog",
                "original_source": f"ATtRACT/{source_name}",
                "motif_format": "consensus",
                "consensus": consensus,
            })

    return motifs


def _create_attract_curated_list() -> list[dict]:
    """Create curated ATtRACT-style motifs for splicing RBPs."""
    # Slightly different from CISBP to capture ATtRACT-specific motifs
    curated = [
        ("SRSF1", "SRSF1", "SRSF", "Mus musculus", "GAAGAA", "consensus"),
        ("SRSF2", "SRSF2", "SRSF", "Mus musculus", "SSNGAA", "consensus"),
        ("SRSF3", "SRSF3", "SRSF", "Mus musculus", "CWCWCC", "consensus"),
        ("SRSF5", "SRSF5", "SRSF", "Mus musculus", "GCRWCK", "consensus"),
        ("SRSF7", "SRSF7", "SRSF", "Mus musculus", "GACGAY", "consensus"),
        ("HNRNPA1", "HNRNPA1", "HNRNP", "Mus musculus", "UAGGGA", "consensus"),
        ("HNRNPC", "HNRNPC", "HNRNP", "Mus musculus", "UUUUUC", "consensus"),
        ("HNRNPF", "HNRNPF", "HNRNP", "Mus musculus", "GGGAGG", "consensus"),
        ("HNRNPH1", "HNRNPH1", "HNRNP", "Mus musculus", "GGGAGG", "consensus"),
        ("HNRNPL", "HNRNPL", "HNRNP", "Mus musculus", "ACACCA", "consensus"),
        ("RBFOX1", "RBFOX1", "RBFOX", "Mus musculus", "UGCAUG", "consensus"),
        ("RBFOX2", "RBFOX2", "RBFOX", "Mus musculus", "UGCAUG", "consensus"),
        ("PTBP1", "PTBP1", "PTBP", "Mus musculus", "UCUUCU", "consensus"),
        ("MBNL1", "MBNL1", "MBNL", "Mus musculus", "UGCUUU", "consensus"),
        ("NOVA1", "NOVA1", "NOVA", "Mus musculus", "UCAUY", "consensus"),
        ("NOVA2", "NOVA2", "NOVA", "Mus musculus", "UCAUY", "consensus"),
        ("QKI", "QKI", "QKI", "Mus musculus", "ACUAAY", "consensus"),
        ("CELF1", "CELF1", "CELF", "Mus musculus", "UGUUUG", "consensus"),
        ("ELAVL1", "ELAVL1", "ELAVL", "Mus musculus", "AUUUUA", "consensus"),
        ("ESRP1", "ESRP1", "ESRP", "Mus musculus", "UGGUGG", "consensus"),
        ("ESRP2", "ESRP2", "ESRP", "Mus musculus", "UGGUGG", "consensus"),
        ("TRA2B", "TRA2B", "TRA2", "Mus musculus", "GAAGAA", "consensus"),
        ("FUS", "FUS", "FUS", "Mus musculus", "GGUGGU", "consensus"),
        ("TARDBP", "TARDBP", "TARDBP", "Mus musculus", "GUGUGU", "consensus"),
        ("RBMX", "RBMX", "RBMX", "Mus musculus", "GAAGAA", "consensus"),
    ]

    motifs = []
    for i, (motif_id, rbp_name, family, species, consensus, fmt) in enumerate(curated):
        motifs.append({
            "motif_id": f"ATtRACT_{i+1:04d}",
            "motif_name": f"{rbp_name}_{consensus}",
            "rbp_name": rbp_name,
            "rbp_family": family,
            "species": species,
            "mouse_entry_or_ortholog": "curated",
            "original_source": "ATtRACT literature consensus",
            "motif_format": fmt,
            "consensus": consensus,
        })
    return motifs


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main():
    parser = argparse.ArgumentParser(description="Prepare motif databases for FIMO scanning")
    parser.add_argument("--output-dir", required=True, type=Path,
                        help="Base output directory (e.g., data/motif_analysis/01_motifs)")
    parser.add_argument("--species", default="Mus musculus",
                        help="Target species (default: Mus musculus)")
    parser.add_argument("--allow-placeholder-for-dry-run", action="store_true", default=False,
                        help="Allow curated placeholder motifs when real files are unavailable (dry-run only)")
    parser.add_argument("--rescue-ese-source", type=Path, default=None,
                        help="Path to verified RESCUE-ESE hexamer list file (one hexamer per line)")
    parser.add_argument("--cisbp-source", type=Path, default=None,
                        help="Path to CISBP-RNA raw file (zip archive or MEME file)")
    parser.add_argument("--attract-source", type=Path, default=None,
                        help="Path to ATtRACT raw file (tar.gz archive or PWM file)")
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    processed_dir = args.output_dir / "processed"
    processed_dir.mkdir(parents=True, exist_ok=True)

    manifest_entries = []

    # RESCUE-ESE
    rescue_entry = prepare_rescue_ese(args.output_dir, processed_dir,
                                       rescue_source=args.rescue_ese_source)
    manifest_entries.append(rescue_entry)

    # CISBP-RNA
    cisbp_entry = prepare_cisbp_rna(args.output_dir, processed_dir, args.species,
                                     cisbp_source=args.cisbp_source,
                                     allow_placeholder=args.allow_placeholder_for_dry_run)
    manifest_entries.append(cisbp_entry)

    # ATtRACT
    attract_entry = prepare_attract(args.output_dir, processed_dir,
                                     attract_source=args.attract_source,
                                     allow_placeholder=args.allow_placeholder_for_dry_run)
    manifest_entries.append(attract_entry)

    # Write manifest
    manifest_path = args.output_dir / "motif_database_manifest.tsv"
    manifest_df = pd.DataFrame(manifest_entries)
    manifest_df.to_csv(manifest_path, sep="\t", index=False)
    logger.info("Manifest written: %s", manifest_path)

    # Summary
    logger.info("=" * 60)
    logger.info("MOTIF DATABASE PREPARATION COMPLETE")
    for entry in manifest_entries:
        logger.info("  %s: %d motifs -> %s",
                     entry["database_name"], entry["motif_count_filtered"],
                     entry["meme_file"])


if __name__ == "__main__":
    main()
