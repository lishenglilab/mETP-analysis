#!/usr/bin/env python
"""Utilities for GTF parsing, FASTA extraction, coordinate handling, and event ID parsing.

SUPPA2 event_id formats (from SUPPA2 documentation):
  SE: gene;SE:chr:C1-C2:D1-D2:strand
      C1-C2: upstream flanking exonic region (constant)
      D1-D2: downstream flanking exonic region (constant)
      The alternative/skipped exon sits between C2 and D1.

  A3: gene;A3:chr:C1-C2:C1-D1:strand
      Two exons sharing the same 5' boundary (same start on +, same end on -).
      C2 < D1 on + strand (short vs long form).

  A5: gene;A5:chr:C1-C2:D1-C2:strand
      Two exons sharing the same 3' boundary (same end on +, same start on -).
      D1 < C1 on + strand (short vs long form).

  RI: gene;RI:chr:C1:C2-D1:D2:strand
      C1: upstream exon end
      C2-D1: retained intron
      D2: downstream exon start

Genomic coordinates are 1-based closed in GTF and event IDs.
All internal processing uses 0-based half-open.
"""

from __future__ import annotations

import csv
import gzip
import logging
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from pyfaidx import Fasta

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Coordinate helpers
# ---------------------------------------------------------------------------


def to_0based_halfopen(start_1b: int, end_1b: int) -> tuple[int, int]:
    """Convert 1-based closed [s, e] to 0-based half-open [s-1, e)."""
    return start_1b - 1, end_1b


def to_1based_closed(start_0b: int, end_0b: int) -> tuple[int, int]:
    """Convert 0-based half-open [s, e) to 1-based closed [s+1, e]."""
    return start_0b + 1, end_0b


def clamp_window(
    window_start: int,
    window_end: int,
    chrom_length: int,
    *,
    forbidden_intervals: Optional[list[tuple[int, int]]] = None,
) -> tuple[int, int, int, bool]:
    """Clamp a 0-based half-open window to [0, chrom_length) and trim against forbidden intervals.

    Returns (clamped_start, clamped_end, actual_length, truncated).
    """
    original_len = window_end - window_start
    clamped_start = max(0, window_start)
    clamped_end = min(chrom_length, window_end)

    if forbidden_intervals:
        for fb_start, fb_end in forbidden_intervals:
            # If the window overlaps a forbidden region from the right, truncate
            if clamped_start < fb_start < clamped_end:
                clamped_end = fb_start
            # If from the left
            if clamped_start < fb_end < clamped_end:
                clamped_start = fb_end

    actual_len = max(0, clamped_end - clamped_start)
    truncated = actual_len < original_len
    return clamped_start, clamped_end, actual_len, truncated


def reverse_complement(seq: str) -> str:
    """Reverse complement a DNA sequence."""
    comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N",
             "a": "t", "t": "a", "c": "g", "g": "c", "n": "n"}
    return "".join(comp.get(b, b) for b in reversed(seq))


# ---------------------------------------------------------------------------
# Event ID parsing
# ---------------------------------------------------------------------------

# Regex to parse SUPPA2 event IDs
EVENT_ID_RE = re.compile(
    r"^(?P<gene_id>[^;]+);"
    r"(?P<event_type>SE|A3|A5|RI|MX|AF|AL):"
    r"(?P<chrom>[^:]+):"
    r"(?P<coords>.+):"
    r"(?P<strand>[+\-])$"
)


def parse_event_id(event_id: str) -> dict:
    """Parse a SUPPA2 event_id string. Returns dict with keys:
    gene_id, event_type, chrom, coords_str, strand, coords (list of coord pairs).
    """
    m = EVENT_ID_RE.match(str(event_id))
    if not m:
        raise ValueError(f"Cannot parse event_id: {event_id!r}")
    d = m.groupdict()
    # Parse coordinates
    coord_parts = d["coords"].split(":")
    coords = []
    for part in coord_parts:
        if "-" in part:
            s, e = part.split("-")
            coords.append((int(s), int(e)))
        else:
            coords.append(int(part))
    d["coords"] = coords
    return d


def get_se_windows(parsed: dict) -> dict:
    """Get scan windows for an SE (cassette exon) event.

    Returns dict with keys: alt_exon_body, upstream_flanking_intron_250,
    downstream_flanking_intron_250.
    All coordinates are 0-based half-open.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    # SUPPA2 SE format: C1-C2:D1-D2 where alternative exon is between C2 and D1
    c1, c2 = coords[0]
    d1, d2 = coords[1]

    if strand == "+":
        # alt exon = C2 to D1
        alt_exon_0b = to_0based_halfopen(c2, d1)  # [c2-1, d1)
        # upstream intron = adjacent to C2 (upstream of alt exon in transcript dir)
        up_intron_start_0b = c2 - 1 - 250  # upstream -> left on + strand
        up_intron_end_0b = c2 - 1
        # downstream intron = adjacent to D1
        dn_intron_start_0b = d1  # downstream -> right on + strand
        dn_intron_end_0b = d1 + 250
    else:
        # - strand: transcription goes right to left
        # alt exon = D1 to C2 (the region between the two constant exons)
        alt_exon_0b = to_0based_halfopen(d1, c2)  # [d1-1, c2)
        # upstream flanking = adjacent to C2 (right side, higher coords = 5' end of transcript)
        up_intron_start_0b = c2
        up_intron_end_0b = c2 + 250
        # downstream flanking = adjacent to D1 (left side, lower coords = 3' end of transcript)
        dn_intron_start_0b = d1 - 1 - 250
        dn_intron_end_0b = d1 - 1

    return {
        "alt_exon_body": alt_exon_0b,
        "upstream_flanking_intron_250": (up_intron_start_0b, up_intron_end_0b),
        "downstream_flanking_intron_250": (dn_intron_start_0b, dn_intron_end_0b),
        "chrom": chrom,
        "strand": strand,
    }


def get_a3ss_windows(parsed: dict) -> dict:
    """Get scan windows for an A3SS event.

    SUPPA2 A3 format: C1-C2:C1-D1 (two pairs share one coordinate).
    The shared coordinate is the constant splice site.
    The two non-shared coordinates are the competing 3' (acceptor) sites.
    Works for both strands by detecting shared vs non-shared coordinates.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    (a1, a2), (b1, b2) = coords

    # Find shared coordinate (appears in both pairs)
    set1 = {a1, a2}
    set2 = {b1, b2}
    shared = (set1 & set2).pop()

    # The two non-shared coordinates are the competing 3' acceptor sites
    nonshared = sorted(set1 ^ set2)
    acceptor_a, acceptor_b = nonshared[0], nonshared[1]  # genomic order

    # variable exonic segment — uses validated coordinate rule
    var_exon_0b = get_variable_segment_between_sites("A3", strand, acceptor_a, acceptor_b)[:2]

    if strand == "+":
        # 3' acceptors → intron is DOWNSTREAM (right, higher coords)
        prox_intron_1_0b = (acceptor_a, acceptor_a + 250)
        prox_intron_2_0b = (acceptor_b, acceptor_b + 250)
    else:
        # - strand: 3' acceptors → intron is DOWNSTREAM in transcript dir = LEFT (lower coords)
        prox_intron_1_0b = (acceptor_a - 1 - 250, acceptor_a - 1)
        prox_intron_2_0b = (acceptor_b - 1 - 250, acceptor_b - 1)

    return {
        "variable_exonic_segment": var_exon_0b,
        "proximal_intronic_250_acceptor_1": prox_intron_1_0b,
        "proximal_intronic_250_acceptor_2": prox_intron_2_0b,
        "chrom": chrom,
        "strand": strand,
    }


def get_a5ss_windows(parsed: dict) -> dict:
    """Get scan windows for an A5SS event.

    SUPPA2 A5 format: C1-C2:D1-C2 (two pairs share one coordinate).
    The shared coordinate is the constant 3' (acceptor) site.
    The two non-shared coordinates are the competing 5' (donor) sites.
    Works for both strands by detecting shared vs non-shared coordinates.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    (a1, a2), (b1, b2) = coords

    # Find shared coordinate (appears in both pairs)
    set1 = {a1, a2}
    set2 = {b1, b2}
    shared = (set1 & set2).pop()

    # The two non-shared coordinates are the competing 5' donor sites
    nonshared = sorted(set1 ^ set2)
    donor_a, donor_b = nonshared[0], nonshared[1]  # genomic order

    # variable exonic segment — uses validated coordinate rule
    var_exon_0b = get_variable_segment_between_sites("A5", strand, donor_a, donor_b)[:2]

    if strand == "+":
        # 5' donors → intron is UPSTREAM (left, lower coords)
        prox_intron_1_0b = (donor_a - 1 - 250, donor_a - 1)
        prox_intron_2_0b = (donor_b - 1 - 250, donor_b - 1)
    else:
        # - strand: 5' donors → intron is UPSTREAM in transcript dir = RIGHT (higher coords)
        prox_intron_1_0b = (donor_a, donor_a + 250)
        prox_intron_2_0b = (donor_b, donor_b + 250)

    return {
        "variable_exonic_segment": var_exon_0b,
        "proximal_intronic_250_donor_1": prox_intron_1_0b,
        "proximal_intronic_250_donor_2": prox_intron_2_0b,
        "chrom": chrom,
        "strand": strand,
    }


# Sentinel for "no valid intronic window found in GTF"
NO_VALID_WINDOW = (-1, -1)


def get_variable_segment_between_sites(
    event_type: str, strand: str, site_a: int, site_b: int
) -> tuple[int, int, str]:
    """Return 0-based half-open interval for A3/A5 variable_exonic_segment.

    Rule derived from QC_A3_A5_variable_segment_coordinate_summary.tsv:
      - A3 + strand: B_shifted_left = [site_a - 1, site_b - 1)
      - A3 - strand: A_current      = [site_a, site_b)
      - A5 + strand: A_current      = [site_a, site_b)
      - A5 - strand: B_shifted_left = [site_a - 1, site_b - 1)

    coord_rule is for debug/assert and does not need to be written to metadata.
    """
    if (event_type == "A3" and strand == "+") or (event_type == "A5" and strand == "-"):
        return site_a - 1, site_b - 1, "B_shifted_left"
    else:
        return site_a, site_b, "A_current"


def find_adjacent_exon_boundaries(
    gene_exon_index: dict,
    gene_id: str,
    chrom: str,
    strand: str,
    position: int,
    direction: str,  # "upstream" or "downstream" relative to transcript
) -> int | None:
    """Find the nearest exon boundary adjacent to a position.

    For transcript-oriented direction:
    - "upstream" (5' side): on + strand = lower coords; on - strand = higher coords
    - "downstream" (3' side): on + strand = higher coords; on - strand = lower coords

    Returns the exon boundary coordinate (0-based half-open) or None if not found.
    """
    exons = gene_exon_index.get(gene_id, [])
    if not exons:
        return None

    # Filter to same chrom and strand, sort by position
    relevant = [(s, e) for c, s, e, st, _ in exons if c == chrom and st == strand]
    if not relevant:
        return None
    relevant.sort(key=lambda x: x[0])

    if direction == "downstream":
        if strand == "+":
            # Find first exon start AFTER position
            for ex_s, ex_e in relevant:
                if ex_s >= position:
                    return ex_s
            return None
        else:
            # - strand: downstream (3') = lower coords
            # Find last exon end BEFORE position
            best = None
            for ex_s, ex_e in relevant:
                if ex_e <= position:
                    best = ex_e
            return best
    elif direction == "upstream":
        if strand == "+":
            # Find last exon end BEFORE position
            best = None
            for ex_s, ex_e in relevant:
                if ex_e <= position:
                    best = ex_e
            return best
        else:
            # - strand: upstream (5') = higher coords
            # Find first exon start AFTER position
            for ex_s, ex_e in relevant:
                if ex_s >= position:
                    return ex_s
            return None
    return None


def get_gtf_aware_intronic_windows(
    parsed: dict,
    gene_exon_index: dict,
    genome_sizes: dict,
) -> dict:
    """Compute intronic windows that are verified against GTF exon boundaries.

    Returns the same format as get_se_windows/get_a3ss_windows/get_a5ss_windows,
    but with intronic windows trimmed to exclude any exon overlap.

    For windows where no valid intronic region exists (e.g., exon too close),
    the window is set to NO_VALID_WINDOW with a note.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]
    gene_id = parsed["gene_id"]
    etype = parsed["event_type"]

    if etype == "SE":
        c1, c2 = coords[0]
        d1, d2 = coords[1]

        if strand == "+":
            alt_exon_0b = (c2 - 1, d1)  # alt exon [c2-1, d1)
            # Upstream intron: between upstream exon end and alt exon start
            up_exon_end = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, c2 - 1, "upstream"
            )
            if up_exon_end is not None and up_exon_end < c2 - 1:
                up_intron_start = max(up_exon_end, c2 - 1 - 250)
                up_intron_end = c2 - 1
            else:
                up_intron_start, up_intron_end = NO_VALID_WINDOW

            # Downstream intron: between alt exon end and downstream exon start
            dn_exon_start = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, d1, "downstream"
            )
            if dn_exon_start is not None and dn_exon_start > d1:
                dn_intron_start = d1
                dn_intron_end = min(dn_exon_start, d1 + 250)
            else:
                dn_intron_start, dn_intron_end = NO_VALID_WINDOW
        else:
            # - strand
            alt_exon_0b = (d1 - 1, c2)  # [d1-1, c2)
            # Upstream intron (5' side = higher coords on - strand)
            up_exon_end = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, c2, "upstream"
            )
            if up_exon_end is not None and up_exon_end > c2:
                up_intron_start = c2
                up_intron_end = min(up_exon_end, c2 + 250)
            else:
                up_intron_start, up_intron_end = NO_VALID_WINDOW

            # Downstream intron (3' side = lower coords on - strand)
            dn_exon_start = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, d1 - 1, "downstream"
            )
            if dn_exon_start is not None and dn_exon_start < d1 - 1:
                dn_intron_start = max(dn_exon_start, d1 - 1 - 250)
                dn_intron_end = d1 - 1
            else:
                dn_intron_start, dn_intron_end = NO_VALID_WINDOW

        return {
            "alt_exon_body": alt_exon_0b,
            "upstream_flanking_intron_250": (up_intron_start, up_intron_end),
            "downstream_flanking_intron_250": (dn_intron_start, dn_intron_end),
            "chrom": chrom,
            "strand": strand,
        }

    elif etype == "A3":
        (a1, a2), (b1, b2) = coords
        set1, set2 = {a1, a2}, {b1, b2}
        shared = (set1 & set2).pop()
        nonshared = sorted(set1 ^ set2)
        acceptor_a, acceptor_b = nonshared[0], nonshared[1]
        var_exon_0b = get_variable_segment_between_sites("A3", strand, acceptor_a, acceptor_b)[:2]

        if strand == "+":
            # 3' acceptors → intron downstream (right)
            dn_ex_a = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, acceptor_a, "downstream"
            )
            prox_a = (acceptor_a, min(dn_ex_a, acceptor_a + 250)) if dn_ex_a and dn_ex_a > acceptor_a else NO_VALID_WINDOW
            dn_ex_b = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, acceptor_b, "downstream"
            )
            prox_b = (acceptor_b, min(dn_ex_b, acceptor_b + 250)) if dn_ex_b and dn_ex_b > acceptor_b else NO_VALID_WINDOW
        else:
            # - strand: 3' acceptors → intron downstream (left, lower coords)
            dn_ex_a = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, acceptor_a - 1, "downstream"
            )
            prox_a = (max(dn_ex_a, acceptor_a - 1 - 250), acceptor_a - 1) if dn_ex_a is not None and dn_ex_a < acceptor_a - 1 else NO_VALID_WINDOW
            dn_ex_b = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, acceptor_b - 1, "downstream"
            )
            prox_b = (max(dn_ex_b, acceptor_b - 1 - 250), acceptor_b - 1) if dn_ex_b is not None and dn_ex_b < acceptor_b - 1 else NO_VALID_WINDOW

        return {
            "variable_exonic_segment": var_exon_0b,
            "proximal_intronic_250_acceptor_1": prox_a,
            "proximal_intronic_250_acceptor_2": prox_b,
            "chrom": chrom,
            "strand": strand,
        }

    elif etype == "A5":
        (a1, a2), (b1, b2) = coords
        set1, set2 = {a1, a2}, {b1, b2}
        shared = (set1 & set2).pop()
        nonshared = sorted(set1 ^ set2)
        donor_a, donor_b = nonshared[0], nonshared[1]
        var_exon_0b = get_variable_segment_between_sites("A5", strand, donor_a, donor_b)[:2]

        if strand == "+":
            # 5' donors → intron upstream (left)
            up_ex_a = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, donor_a - 1, "upstream"
            )
            prox_a = (max(up_ex_a, donor_a - 1 - 250), donor_a - 1) if up_ex_a is not None and up_ex_a < donor_a - 1 else NO_VALID_WINDOW
            up_ex_b = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, donor_b - 1, "upstream"
            )
            prox_b = (max(up_ex_b, donor_b - 1 - 250), donor_b - 1) if up_ex_b is not None and up_ex_b < donor_b - 1 else NO_VALID_WINDOW
        else:
            # - strand: 5' donors → intron upstream (right, higher coords)
            up_ex_a = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, donor_a, "upstream"
            )
            prox_a = (donor_a, min(up_ex_a, donor_a + 250)) if up_ex_a is not None and up_ex_a > donor_a else NO_VALID_WINDOW
            up_ex_b = find_adjacent_exon_boundaries(
                gene_exon_index, gene_id, chrom, strand, donor_b, "upstream"
            )
            prox_b = (donor_b, min(up_ex_b, donor_b + 250)) if up_ex_b is not None and up_ex_b > donor_b else NO_VALID_WINDOW

        return {
            "variable_exonic_segment": var_exon_0b,
            "proximal_intronic_250_donor_1": prox_a,
            "proximal_intronic_250_donor_2": prox_b,
            "chrom": chrom,
            "strand": strand,
        }

    else:
        raise ValueError(f"Unsupported event type for GTF-aware windows: {etype}")


def get_ri_windows(parsed: dict) -> dict:
    """Get scan windows for an RI (retained intron) event.

    SUPPA2 RI format: C1:C2-D1:D2 (1-based closed)
      C1: upstream exon end
      C2-D1: retained intron
      D2: downstream exon start

    All returned coordinates are 0-based half-open.

    For + strand: 5' end = low genomic coords (left), 3' end = high coords (right).
    For - strand: 5' end = high genomic coords (right), 3' end = low coords (left).

    Unit tests:
      - intron >= 250 nt → windows are exactly 250 bp
      - intron < 250 nt → windows equal intron length
      - + strand 5' end at low-coordinate side
      - - strand 5' end at high-coordinate side
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    c1 = coords[0]      # 1-based: upstream exon end
    c2, d1 = coords[1]  # 1-based: retained intron start, end
    d2 = coords[2]      # 1-based: downstream exon start

    # 0-based half-open intron interval
    intron_start_0b = c2 - 1   # intron_start_0b
    intron_end_0b = d1         # intron_end_0b (half-open, so = d1 not d1-1)

    if strand == "+":
        # 5' = low coords: first 250 nt of intron
        ri_5prime_0b = (intron_start_0b, min(intron_start_0b + 250, intron_end_0b))
        # 3' = high coords: last 250 nt of intron
        ri_3prime_0b = (max(intron_start_0b, intron_end_0b - 250), intron_end_0b)
    else:
        # - strand: 5' = high coords (right), 3' = low coords (left)
        ri_5prime_0b = (max(intron_start_0b, intron_end_0b - 250), intron_end_0b)
        ri_3prime_0b = (intron_start_0b, min(intron_start_0b + 250, intron_end_0b))

    return {
        "retained_intron_5prime_end_250": ri_5prime_0b,
        "retained_intron_3prime_end_250": ri_3prime_0b,
        "chrom": chrom,
        "strand": strand,
    }


def get_mxe_windows(parsed: dict) -> dict:
    """Get scan windows for an MXE (mutually exclusive exon) event.

    SUPPA2 MX format: C1-C2:C3-C4:D1-D2:D3-D4 (1-based closed)
    Exon 1 (isoform 1): between C2 and C3
    Exon 2 (isoform 2): between D2 and D3
    All returned coordinates are 0-based half-open.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    (c1, c2), (c3, c4), (d1, d2), (d3, d4) = coords

    # Mutually exclusive exons in 0-based half-open
    exon1_0b = (c2 - 1, c3)   # [C2, C3] 1-based → 0-based [C2-1, C3)
    exon2_0b = (d2 - 1, d3)   # [D2, D3] 1-based → 0-based [D2-1, D3)

    # Flanking exon-like features (from SUPPA2 coords, 0-based half-open)
    flank_up_1_0b = (c1 - 1, c2)  # C1-C2 → flanking upstream for exon1
    flank_dn_1_0b = (c3 - 1, c4)  # C3-C4 → flanking downstream for exon1
    flank_up_2_0b = (d1 - 1, d2)  # D1-D2 → flanking upstream for exon2
    flank_dn_2_0b = (d3 - 1, d4)  # D3-D4 → flanking downstream for exon2

    # Expected intervals: only the internal intron is determinable from SUPPA2 coords.
    # External flanking introns require GTF context (actual adjacent exons beyond SUPPA2 flanking regions).
    # In SUPPA2, flanking regions share boundary coords with alt exons (C2=exon1_start, C3=exon1_end etc.),
    # so there is no intron BETWEEN the flanking region and the alt exon — they are adjacent.
    # Mark external flanking expected intervals as not_determinable.
    ei_up_1 = (-1, -1)   # not_determinable: need GTF for actual upstream exon
    ei_dn_1 = (-1, -1)   # not_determinable: need GTF for actual downstream exon
    ei_up_2 = (-1, -1)
    ei_dn_2 = (-1, -1)
    # Internal intron is determinable and computed below

    # Genomic ordering (for internal intron computation)
    if exon1_0b[0] < exon2_0b[0]:
        genomic_left = exon1_0b
        genomic_right = exon2_0b
        genomic_left_label = "exon_1"
        genomic_right_label = "exon_2"
    else:
        genomic_left = exon2_0b
        genomic_right = exon1_0b
        genomic_left_label = "exon_2"
        genomic_right_label = "exon_1"

    # Transcript ordering (based on strand)
    if strand == "+":
        tx_upstream = genomic_left
        tx_downstream = genomic_right
        tx_upstream_label = genomic_left_label
        tx_downstream_label = genomic_right_label
    else:
        tx_upstream = genomic_right
        tx_downstream = genomic_left
        tx_upstream_label = genomic_right_label
        tx_downstream_label = genomic_left_label

    # Internal intron (genomic interval between the two exons)
    internal_intron_start = genomic_left[1]
    internal_intron_end = genomic_right[0]
    internal_intron_interval = (internal_intron_start, internal_intron_end)

    # Midpoint-based dynamic splitting
    intron_len = internal_intron_end - internal_intron_start
    if intron_len > 0:
        midpoint = (internal_intron_start + internal_intron_end) // 2
        # Left-side window: from internal_intron_start, up to 250bp, not past midpoint
        left_win = (internal_intron_start, min(internal_intron_start + 250, midpoint))
        # Right-side window: from midpoint or (end-250), up to internal_intron_end
        right_win = (max(midpoint, internal_intron_end - 250), internal_intron_end)
        dynamic_truncation = (intron_len < 500)
    else:
        left_win = (internal_intron_start, internal_intron_start)
        right_win = (internal_intron_end, internal_intron_end)
        dynamic_truncation = True
        intron_len = 0

    # Assign transcript orientation to the internal intron windows
    if strand == "+":
        # left = transcript-downstream of exon 1 = donor-side (downstream) of upstream exon
        # But actually: left window is near genomic_left exon (which is tx_upstream on +)
        # left window = downstream (donor-side) of genomic_left exon
        # right window = upstream (acceptor-side) of genomic_right exon
        dn_intron_exon_left = left_win   # downstream of genomic_left exon
        up_intron_exon_right = right_win  # upstream of genomic_right exon
        # Assign to specific exons
        if genomic_left_label == "exon_1":
            mxe_downstream_intronic_250_exon_1 = left_win
            mxe_upstream_intronic_250_exon_2 = right_win
        else:
            mxe_downstream_intronic_250_exon_2 = left_win
            mxe_upstream_intronic_250_exon_1 = right_win
    else:
        # - strand: left = upstream of tx_downstream exon, right = downstream of tx_upstream exon
        up_intron_exon_left = left_win
        dn_intron_exon_right = right_win
        if genomic_left_label == "exon_1":
            mxe_upstream_intronic_250_exon_1 = left_win
            mxe_downstream_intronic_250_exon_2 = right_win
        else:
            mxe_upstream_intronic_250_exon_2 = left_win
            mxe_downstream_intronic_250_exon_1 = right_win

    # Flanking intronic windows (non-internal side of each exon)
    if strand == "+":
        # Exon 1 upstream (5' side, left): left of exon1
        up1_250 = (exon1_0b[0] - 250, exon1_0b[0])
        # Exon 2 downstream (3' side, right): right of exon2
        dn2_250 = (exon2_0b[1], exon2_0b[1] + 250)
    else:
        # Exon 1 upstream (5' side, right on - strand): right of exon1
        up1_250 = (exon1_0b[1], exon1_0b[1] + 250)
        # Exon 2 downstream (3' side, left on - strand): left of exon2
        dn2_250 = (exon2_0b[0] - 250, exon2_0b[0])

    result = {
        "mxe_exon_body_1": exon1_0b,
        "mxe_exon_body_2": exon2_0b,
        "flanking_upstream_exon_1": flank_up_1_0b,
        "flanking_downstream_exon_1": flank_dn_1_0b,
        "flanking_upstream_exon_2": flank_up_2_0b,
        "flanking_downstream_exon_2": flank_dn_2_0b,
        "genomic_left_alt_exon": genomic_left,
        "genomic_right_alt_exon": genomic_right,
        "genomic_left_label": genomic_left_label,
        "genomic_right_label": genomic_right_label,
        "transcript_upstream_exon": tx_upstream,
        "transcript_downstream_exon": tx_downstream,
        "transcript_upstream_label": tx_upstream_label,
        "transcript_downstream_label": tx_downstream_label,
        "internal_intron_interval": internal_intron_interval,
        "internal_intron_length": intron_len,
        "dynamic_truncation_applied": dynamic_truncation,
        "chrom": chrom,
        "strand": strand,
    }

    # Set flanking windows per exon
    if genomic_left_label == "exon_1":
        result["mxe_downstream_intronic_250_exon_1"] = left_win
        result["mxe_upstream_intronic_250_exon_2"] = right_win
        result["mxe_upstream_intronic_250_exon_1"] = up1_250
        result["mxe_downstream_intronic_250_exon_2"] = dn2_250
        result["genomic_order_label"] = {"exon_1": "genomic_left", "exon_2": "genomic_right"}
        result["transcript_order_label"] = {
            "exon_1": "transcript_upstream" if tx_upstream_label == "exon_1" else "transcript_downstream",
            "exon_2": "transcript_downstream" if tx_downstream_label == "exon_2" else "transcript_upstream",
        }
    else:
        result["mxe_downstream_intronic_250_exon_2"] = left_win
        result["mxe_upstream_intronic_250_exon_1"] = right_win
        result["mxe_downstream_intronic_250_exon_1"] = dn2_250
        result["mxe_upstream_intronic_250_exon_2"] = up1_250
        result["genomic_order_label"] = {"exon_1": "genomic_right", "exon_2": "genomic_left"}
        result["transcript_order_label"] = {
            "exon_1": "transcript_downstream" if tx_downstream_label == "exon_1" else "transcript_upstream",
            "exon_2": "transcript_upstream" if tx_upstream_label == "exon_2" else "transcript_downstream",
        }

    # Expected intervals for intronic windows
    # External flanking: not_determinable (need GTF for actual adjacent exons)
    result["expected_interval_mxe_upstream_1"] = ei_up_1
    result["expected_interval_mxe_downstream_1"] = ei_dn_1
    result["expected_interval_mxe_upstream_2"] = ei_up_2
    result["expected_interval_mxe_downstream_2"] = ei_dn_2
    # Internal intron: determinable — the full genomic interval between the two alt exons
    # Assigned per-window based on which side of the internal intron the window falls on
    result["expected_interval_source"] = {
        "mxe_upstream_intronic_250_exon_1": "not_determinable_external_flanking",
        "mxe_downstream_intronic_250_exon_1": "not_determinable_external_flanking",
        "mxe_upstream_intronic_250_exon_2": "not_determinable_external_flanking",
        "mxe_downstream_intronic_250_exon_2": "not_determinable_external_flanking",
    }
    # Override for windows that fall on the internal intron side
    if genomic_left_label == "exon_1":
        # exon1 is left, exon2 is right. Internal windows: downstream of exon1, upstream of exon2
        result["expected_interval_mxe_downstream_1"] = internal_intron_interval
        result["expected_interval_mxe_upstream_2"] = internal_intron_interval
        result["expected_interval_source"]["mxe_downstream_intronic_250_exon_1"] = "mxe_internal_intron"
        result["expected_interval_source"]["mxe_upstream_intronic_250_exon_2"] = "mxe_internal_intron"
    else:
        # exon2 is left, exon1 is right. Internal windows: downstream of exon2, upstream of exon1
        result["expected_interval_mxe_downstream_2"] = internal_intron_interval
        result["expected_interval_mxe_upstream_1"] = internal_intron_interval
        result["expected_interval_source"]["mxe_downstream_intronic_250_exon_2"] = "mxe_internal_intron"
        result["expected_interval_source"]["mxe_upstream_intronic_250_exon_1"] = "mxe_internal_intron"

    return result


def get_afe_windows(parsed: dict) -> dict:
    """Get scan windows for an AFE (alternative first exon) event.

    SUPPA2 AF format: coord1:coord2-coord3:coord4:coord5-coord6 (1-based closed)
    The two alternative first exons share the same 3' end (donor site).
    Exon bodies are identified as the pairs (tuples) among the 4 coord parts.
    All returned coordinates are 0-based half-open.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    # Identify pairs (tuples) — these are the exon body intervals
    pairs = [c for c in coords if isinstance(c, tuple)]
    if len(pairs) != 2:
        raise ValueError(f"AFE: expected 2 exon-body pairs, got {len(pairs)} from coords={coords}")

    exon1_pair, exon2_pair = pairs[0], pairs[1]

    # Alternative first exons in 0-based half-open
    exon1_0b = (exon1_pair[0] - 1, exon1_pair[1])
    exon2_0b = (exon2_pair[0] - 1, exon2_pair[1])

    # Shared 3' end (donor site) — the maximum end coordinate among exon bodies
    shared_end_1b = max(exon1_pair[1], exon2_pair[1])
    shared_end_0b = shared_end_1b  # 1-based end → 0-based half-open end

    if strand == "+":
        dn_intron_0b = (shared_end_0b, shared_end_0b + 250)
    else:
        dn_intron_0b = (shared_end_0b - 250, shared_end_0b)

    return {
        "afe_exon_body_1": exon1_0b,
        "afe_exon_body_2": exon2_0b,
        "afe_downstream_intronic_250": dn_intron_0b,
        "chrom": chrom,
        "strand": strand,
        "expected_interval_afe_downstream": (-1, -1),  # not_determinable from SUPPA2 coords alone
        "expected_interval_status": "not_determinable",
        "expected_interval_source": "afe_downstream_intronic",
    }


def get_ale_windows(parsed: dict) -> dict:
    """Get scan windows for an ALE (alternative last exon) event.

    SUPPA2 AL format: coord1-coord2:coord3:coord4-coord5:coord6 (1-based closed)
    The two alternative last exons share the same 5' start (acceptor site).
    Exon bodies are identified as the pairs (tuples) among the 4 coord parts.
    All returned coordinates are 0-based half-open.
    """
    coords = parsed["coords"]
    strand = parsed["strand"]
    chrom = parsed["chrom"]

    # Identify pairs (tuples) — these are the exon body intervals
    pairs = [c for c in coords if isinstance(c, tuple)]
    if len(pairs) != 2:
        raise ValueError(f"ALE: expected 2 exon-body pairs, got {len(pairs)} from coords={coords}")

    exon1_pair, exon2_pair = pairs[0], pairs[1]

    # Alternative last exons in 0-based half-open
    exon1_0b = (exon1_pair[0] - 1, exon1_pair[1])
    exon2_0b = (exon2_pair[0] - 1, exon2_pair[1])

    # Shared 5' start (acceptor site) — the minimum start coordinate among exon bodies
    shared_start_1b = min(exon1_pair[0], exon2_pair[0])
    shared_start_0b = shared_start_1b - 1  # 1-based start → 0-based half-open start

    if strand == "+":
        up_intron_0b = (shared_start_0b - 250, shared_start_0b)
    else:
        up_intron_0b = (shared_start_0b, shared_start_0b + 250)

    return {
        "ale_exon_body_1": exon1_0b,
        "ale_exon_body_2": exon2_0b,
        "ale_upstream_intronic_250": up_intron_0b,
        "chrom": chrom,
        "strand": strand,
        "expected_interval_ale_upstream": (-1, -1),  # not_determinable from SUPPA2 coords alone
        "expected_interval_status": "not_determinable",
        "expected_interval_source": "ale_upstream_intronic",
    }


def get_event_windows(event_id: str) -> dict:
    """Parse event_id and return a dict of scan windows (0-based half-open)."""
    parsed = parse_event_id(event_id)
    etype = parsed["event_type"]

    if etype == "SE":
        windows = get_se_windows(parsed)
    elif etype == "A3":
        windows = get_a3ss_windows(parsed)
    elif etype == "A5":
        windows = get_a5ss_windows(parsed)
    elif etype == "RI":
        windows = get_ri_windows(parsed)
    elif etype == "MX":
        windows = get_mxe_windows(parsed)
    elif etype == "AF":
        windows = get_afe_windows(parsed)
    elif etype == "AL":
        windows = get_ale_windows(parsed)
    else:
        raise ValueError(f"Unsupported event type: {etype}")

    windows["event_type"] = etype
    windows["gene_id"] = parsed["gene_id"]
    return windows


# ---------------------------------------------------------------------------
# GTF parsing
# ---------------------------------------------------------------------------


def parse_gtf_exons(gtf_path: Path) -> pd.DataFrame:
    """Parse exon entries from a GTF file into a DataFrame.

    Returns DataFrame with columns:
    chrom, start_0b, end_0b, strand, gene_id, transcript_id, exon_number
    (0-based half-open coordinates)
    """
    rows = []
    with open(gtf_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#") or line.strip() == "":
                continue
            fields = line.rstrip("\n\r").split("\t")
            if len(fields) < 9:
                continue
            if fields[2] != "exon":
                continue
            chrom = fields[0]
            start_1b = int(fields[3])
            end_1b = int(fields[4])
            strand = fields[6]
            start_0b, end_0b = to_0based_halfopen(start_1b, end_1b)

            # Parse attributes
            attrs = {}
            for part in fields[8].rstrip(";").split("; "):
                if " " in part or "\t" in part:
                    # Handle quoted values
                    m = re.match(r'(\S+)\s+"([^"]*)"', part)
                    if m:
                        attrs[m.group(1)] = m.group(2)
                elif " " not in part:
                    # Handle unquoted key-value
                    kv = part.split(" ", 1)
                    if len(kv) == 2:
                        attrs[kv[0]] = kv[1].strip('"')
                    else:
                        attrs[kv[0]] = ""

            gene_id = attrs.get("gene_id", "")
            transcript_id = attrs.get("transcript_id", "")
            exon_number = attrs.get("exon_number", "")

            rows.append({
                "chrom": chrom,
                "start_0b": start_0b,
                "end_0b": end_0b,
                "strand": strand,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "exon_number": exon_number,
            })

    df = pd.DataFrame(rows)
    if len(df) == 0:
        logger.warning("GTF file contains no exon entries: %s", gtf_path)
        return df

    df["exon_length"] = df["end_0b"] - df["start_0b"]
    return df


def build_gene_exon_index(gtf_exons: pd.DataFrame) -> dict:
    """Build a per-gene index of exon boundaries.

    Returns dict: gene_id -> list of (chrom, start_0b, end_0b, strand, transcript_id)
    sorted by start_0b.
    """
    index = defaultdict(list)
    for _, row in gtf_exons.iterrows():
        index[row["gene_id"]].append((
            row["chrom"], row["start_0b"], row["end_0b"],
            row["strand"], row["transcript_id"]
        ))
    for gene_id in index:
        index[gene_id].sort(key=lambda x: x[1])
    return index


def find_constitutive_exons(
    gtf_exons: pd.DataFrame,
    gene_exon_index: dict,
    excluded_gene_ids: set,
    min_exon_length: int = 30,
    max_exons_per_gene: int = 10,
) -> pd.DataFrame:
    """Identify constitutive exons that are NOT involved in detected AS events.

    A constitutive exon is defined as one that appears in ALL transcripts of a gene
    and is not overlapped by any AS event.

    Returns DataFrame with columns: gene_id, chrom, start_0b, end_0b, strand.
    """
    # Group exons by gene and transcript
    constitutive_rows = []
    for gene_id, exon_list in gene_exon_index.items():
        if gene_id in excluded_gene_ids:
            continue

        # Count how many transcripts contain each exon (by coordinates)
        exon_tx_count = defaultdict(set)
        for chrom, start_0b, end_0b, strand, tx_id in exon_list:
            key = (chrom, start_0b, end_0b, strand)
            exon_tx_count[key].add(tx_id)

        # Get total number of transcripts for this gene
        all_tx = set()
        for _, _, _, _, tx_id in exon_list:
            all_tx.add(tx_id)
        n_total_tx = len(all_tx)

        if n_total_tx == 0:
            continue

        # Select exons present in all transcripts and meeting length threshold
        count = 0
        for (chrom, start_0b, end_0b, strand), txs in exon_tx_count.items():
            if count >= max_exons_per_gene:
                break
            exon_len = end_0b - start_0b
            if exon_len >= min_exon_length and len(txs) == n_total_tx:
                constitutive_rows.append({
                    "gene_id": gene_id,
                    "chrom": chrom,
                    "start_0b": start_0b,
                    "end_0b": end_0b,
                    "strand": strand,
                    "exon_length": exon_len,
                })
                count += 1

    return pd.DataFrame(constitutive_rows)


def find_non_retained_introns(
    gtf_exons: pd.DataFrame,
    gene_exon_index: dict,
    ri_event_introns: set,
    min_intron_length: int = 50,
    max_introns_per_gene: int = 10,
) -> pd.DataFrame:
    """Identify non-retained introns (introns NOT involved in detected RI events).

    Returns DataFrame with columns: gene_id, chrom, start_0b, end_0b, strand.
    """
    intron_rows = []
    for gene_id, exon_list in gene_exon_index.items():
        if not exon_list:
            continue

        # Sort exons by position
        sorted_exons = sorted(exon_list, key=lambda x: x[1])

        count = 0
        for i in range(len(sorted_exons) - 1):
            if count >= max_introns_per_gene:
                break
            _, exon_a_end_0b, _, strand_a, _ = sorted_exons[i]
            _, exon_b_start_0b, _, strand_b, _ = sorted_exons[i + 1]

            # Only introns between exons of the same gene/transcript context
            intron_start_0b = exon_a_end_0b
            intron_end_0b = exon_b_start_0b
            intron_len = intron_end_0b - intron_start_0b

            if intron_len < min_intron_length:
                continue

            intron_key = (sorted_exons[i][0], intron_start_0b, intron_end_0b, strand_a)
            if intron_key in ri_event_introns:
                continue

            intron_rows.append({
                "gene_id": gene_id,
                "chrom": sorted_exons[i][0],
                "start_0b": intron_start_0b,
                "end_0b": intron_end_0b,
                "strand": strand_a,
                "intron_length": intron_len,
            })
            count += 1

    return pd.DataFrame(intron_rows)


def build_phase4_backgrounds(
    gtf_path: Path,
    min_exon_length: int = 30,
) -> dict:
    """Build strict constitutive exon backgrounds for Phase 4 MXE/AFE/ALE enrichment.

    Returns dict with keys:
    - constitutive_first_exon_body: DataFrame (gene_id, chrom, start_0b, end_0b, strand)
    - constitutive_last_exon_body:  DataFrame (gene_id, chrom, start_0b, end_0b, strand)
    - constitutive_internal_exon_body: DataFrame (gene_id, chrom, start_0b, end_0b, strand)
    - ambiguous_first_genes: DataFrame (genes with multiple candidates)
    - ambiguous_last_genes: DataFrame
    - n_first_shared: int
    - n_last_shared: int
    """
    import logging
    logger = logging.getLogger("utils_gtf_fasta")

    exons = []
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or "\texon\t" not in line:
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9:
                continue
            chrom, _, ftype, start, end, _, strand, _, attrs = fields
            attrs_d = {}
            for p in attrs.rstrip(";").split("; "):
                m = re.match(r'(\S+)\s+"([^"]*)"', p)
                if m:
                    attrs_d[m.group(1)] = m.group(2)
            exon_num_raw = attrs_d.get("exon_number", "")
            try:
                exon_num = int(exon_num_raw)
            except (ValueError, TypeError):
                exon_num = None
            exons.append({
                "chrom": chrom, "start_1b": int(start), "end_1b": int(end),
                "strand": strand, "gene_id": attrs_d.get("gene_id", ""),
                "transcript_id": attrs_d.get("transcript_id", ""),
                "exon_number": exon_num,
            })

    exon_df = pd.DataFrame(exons)
    exon_num_valid = exon_df["exon_number"].notna().sum() > 100

    # Group by transcript
    from collections import defaultdict
    tx_groups = defaultdict(list)
    for _, row in exon_df.iterrows():
        tx_groups[row["transcript_id"]].append(row)

    # Per gene: constitutive first/last/internal exons
    gene_tx = defaultdict(list)
    for tx_id, rows in tx_groups.items():
        if len(rows) < 2:
            continue
        gene_id = rows[0]["gene_id"]
        if not gene_id:
            continue
        gene_tx[gene_id].append(rows)

    first_exons = {}      # strict: (chrom,start_0b,end_0b,strand) -> gene_id (len==1 only)
    last_exons = {}       # strict: (chrom,start_0b,end_0b,strand) -> gene_id (len==1 only)
    relaxed_first = {}    # relaxed fallback: genes with len(first_set) > 1
    relaxed_last = {}     # relaxed fallback: genes with len(last_set) > 1
    internal_exons = defaultdict(list)
    n_first_shared = 0
    n_last_shared = 0
    n_relaxed_first = 0
    n_relaxed_last = 0
    n_genes = 0
    n_qualifying_tx = 0

    first_ambiguous = []
    last_ambiguous = []

    for gene_id, tx_list in gene_tx.items():
        n_genes += 1
        first_set = set()
        last_set = set()
        all_exon_intervals = defaultdict(list)  # interval_key -> list of (tx_idx, is_first, is_last)
        for rows in tx_list:
            n_qualifying_tx += 1
            if exon_num_valid and all(r["exon_number"] is not None for r in rows):
                sorted_rows = sorted(rows, key=lambda r: r["exon_number"])
            else:
                strand = rows[0]["strand"]
                if strand == "+":
                    sorted_rows = sorted(rows, key=lambda r: r["start_1b"])
                else:
                    sorted_rows = sorted(rows, key=lambda r: r["end_1b"], reverse=True)
            if sorted_rows:
                first = sorted_rows[0]
                last = sorted_rows[-1]
                f_start_0b, f_end_0b = to_0based_halfopen(first["start_1b"], first["end_1b"])
                l_start_0b, l_end_0b = to_0based_halfopen(last["start_1b"], last["end_1b"])
                first_set.add((first["chrom"], f_start_0b, f_end_0b, first["strand"]))
                last_set.add((last["chrom"], l_start_0b, l_end_0b, last["strand"]))

                # Track all unique exon intervals for internal exon identification
                for r in sorted_rows:
                    s0, e0 = to_0based_halfopen(r["start_1b"], r["end_1b"])
                    all_exon_intervals[(r["chrom"], s0, e0, r["strand"])].append(r)

        # Strict first exon (len==1 only for primary)
        if len(first_set) == 1:
            key = first_set.pop()
            first_exons[key] = gene_id
            n_first_shared += 1
        elif len(first_set) > 1:
            longest = max(first_set, key=lambda k: k[2] - k[1])
            relaxed_first[longest] = gene_id
            n_relaxed_first += 1
            first_ambiguous.append({
                "gene_id": gene_id, "background_type": "constitutive_first_exon_body",
                "n_candidates": len(first_set),
                "candidates": str(sorted(first_set)),
                "selected": str(longest),
            })

        # Strict last exon (len==1 only for primary)
        if len(last_set) == 1:
            key = last_set.pop()
            last_exons[key] = gene_id
            n_last_shared += 1
        elif len(last_set) > 1:
            longest = max(last_set, key=lambda k: k[2] - k[1])
            relaxed_last[longest] = gene_id
            n_relaxed_last += 1
            last_ambiguous.append({
                "gene_id": gene_id, "background_type": "constitutive_last_exon_body",
                "n_candidates": len(last_set),
                "candidates": str(sorted(last_set)),
                "selected": str(longest),
            })

        # Strict internal exons: shared interval, not first, not last
        first_key_set = set()
        last_key_set = set()
        for tx_rows in tx_list:
            if exon_num_valid and all(r["exon_number"] is not None for r in tx_rows):
                sorted_rows = sorted(tx_rows, key=lambda r: r["exon_number"])
            else:
                strand = tx_rows[0]["strand"]
                if strand == "+":
                    sorted_rows = sorted(tx_rows, key=lambda r: r["start_1b"])
                else:
                    sorted_rows = sorted(tx_rows, key=lambda r: r["end_1b"], reverse=True)
            if sorted_rows:
                f = sorted_rows[0]
                l = sorted_rows[-1]
                first_key_set.add((f["chrom"],) + to_0based_halfopen(f["start_1b"], f["end_1b"]) + (f["strand"],))
                last_key_set.add((l["chrom"],) + to_0based_halfopen(l["start_1b"], l["end_1b"]) + (l["strand"],))

        # Internal exon: not in first_set or last_set for ANY transcript
        for interval_key, rows_list in all_exon_intervals.items():
            if interval_key in first_key_set or interval_key in last_key_set:
                continue
            # Check if it's in all transcripts
            if len(rows_list) == len(tx_list):  # appears in every transcript
                s0, e0 = interval_key[1], interval_key[2]
                if e0 - s0 >= min_exon_length:
                    internal_exons[gene_id].append(interval_key)

    # Build DataFrames
    first_rows = [{"gene_id": gid, "chrom": k[0], "start_0b": k[1], "end_0b": k[2], "strand": k[3],
                   "background_type": "constitutive_first_exon_body"} for k, gid in first_exons.items()]
    last_rows = [{"gene_id": gid, "chrom": k[0], "start_0b": k[1], "end_0b": k[2], "strand": k[3],
                  "background_type": "constitutive_last_exon_body"} for k, gid in last_exons.items()]
    relaxed_first_rows = [{"gene_id": gid, "chrom": k[0], "start_0b": k[1], "end_0b": k[2], "strand": k[3],
                          "background_type": "constitutive_first_exon_body_relaxed_longest"} for k, gid in relaxed_first.items()]
    relaxed_last_rows = [{"gene_id": gid, "chrom": k[0], "start_0b": k[1], "end_0b": k[2], "strand": k[3],
                         "background_type": "constitutive_last_exon_body_relaxed_longest"} for k, gid in relaxed_last.items()]

    internal_rows = []
    for gene_id, intervals in internal_exons.items():
        if len(intervals) > 1:
            longest = max(intervals, key=lambda k: k[2] - k[1])
        else:
            longest = intervals[0]
        internal_rows.append({
            "gene_id": gene_id, "chrom": longest[0], "start_0b": longest[1],
            "end_0b": longest[2], "strand": longest[3],
            "background_type": "constitutive_internal_exon_body",
            "selection_reason": "longest_interval_fallback" if len(intervals) > 1 else "unique_shared_exon",
        })

    logger.info("Phase4 backgrounds: strict_first=%d, strict_last=%d, internal=%d, relaxed_first=%d, relaxed_last=%d",
                len(first_rows), len(last_rows), len(internal_rows), len(relaxed_first_rows), len(relaxed_last_rows))

    return {
        "constitutive_first_exon_body": pd.DataFrame(first_rows) if first_rows else pd.DataFrame(),
        "constitutive_last_exon_body": pd.DataFrame(last_rows) if last_rows else pd.DataFrame(),
        "constitutive_internal_exon_body": pd.DataFrame(internal_rows) if internal_rows else pd.DataFrame(),
        "relaxed_first_longest": pd.DataFrame(relaxed_first_rows) if relaxed_first_rows else pd.DataFrame(),
        "relaxed_last_longest": pd.DataFrame(relaxed_last_rows) if relaxed_last_rows else pd.DataFrame(),
        "ambiguous_first_genes": pd.DataFrame(first_ambiguous) if first_ambiguous else pd.DataFrame(),
        "ambiguous_last_genes": pd.DataFrame(last_ambiguous) if last_ambiguous else pd.DataFrame(),
        "n_first_shared": n_first_shared,
        "n_last_shared": n_last_shared,
        "n_relaxed_first": n_relaxed_first,
        "n_relaxed_last": n_relaxed_last,
        "n_last_shared": n_last_shared,
    }


# ---------------------------------------------------------------------------
# FASTA extraction
# ---------------------------------------------------------------------------


def extract_sequence(
    fasta: Fasta,
    chrom: str,
    start_0b: int,
    end_0b: int,
    strand: str,
) -> str:
    """Extract sequence from FASTA. Returns transcript-oriented sequence
    (reverse-complemented for - strand). 0-based half-open coordinates."""
    if end_0b <= start_0b:
        return ""
    # pyfaidx is 1-based
    try:
        seq = fasta[chrom][start_0b:end_0b].seq
    except (KeyError, IndexError, ValueError) as e:
        logger.warning("FASTA extraction failed: %s:%d-%d: %s", chrom, start_0b, end_0b, e)
        return ""

    if strand == "-":
        seq = reverse_complement(seq)
    return seq


def gc_content(seq: str) -> float:
    """GC content as fraction 0-1."""
    if not seq:
        return 0.0
    seq_upper = seq.upper()
    gc = seq_upper.count("G") + seq_upper.count("C")
    return gc / len(seq_upper)


def n_content(seq: str) -> float:
    """N content as fraction 0-1."""
    if not seq:
        return 0.0
    return seq.upper().count("N") / len(seq)


def chrom_sizes_from_fasta(fasta_path: Path) -> dict:
    """Get chromosome sizes from a FASTA index."""
    fasta = Fasta(str(fasta_path))
    return {chrom: len(fasta[chrom]) for chrom in fasta.keys()}
