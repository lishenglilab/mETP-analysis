#!/usr/bin/env python3
"""Proteome Discoverer export and pdResult helpers."""

from __future__ import annotations

import gzip
import sqlite3
from pathlib import Path

from .io_utils import ensure_dir


TABLE_FIELDS = {
    "TargetProteins": [
        "UniqueSequenceID",
        "Accession",
        "Description",
        "NumberOfAminoAcids",
        "PsmCount",
        "PeptideGroupCount",
        "UniquePeptidesCount",
        "GroupUniquePeptidesCount",
        "ExcludedBy",
        "Checked",
        "IsMasterProtein",
        "NumberOfProteinGroups",
        "ProteinGroupIDs",
        "SumPEPScore",
        "NumberOfRazorPeptides",
    ],
    "TargetProteinGroups": [
        "ProteinGroupID",
        "ProteinCount",
        "UniquePeptidesCount",
        "PeptideGroupCount",
        "PsmCount",
        "MasterProteinDescription",
        "ExcludedBy",
        "Checked",
    ],
    "TargetPeptideGroups": [
        "PeptideGroupID",
        "Sequence",
        "UniqueSequenceID",
        "SequenceLength",
        "PsmAmbiguity",
        "PsmCount",
        "ParentProteinCount",
        "ParentProteinAccessions",
        "TheoreticalMass",
        "MissedCleavages",
        "ExcludedBy",
        "Checked",
        "QvalityPEP",
        "Qvalityqvalue",
        "Confidence",
        "NumberOfProteinGroups",
        "MasterProteinAccessions",
        "MasterProteinDescriptions",
        "AnnotatedSequence",
        "PositionsinMasterProteins",
        "FoundinFiles",
        "FoundinSamples",
        "FoundinSampleGroups",
    ],
    "TargetPsms": [
        "WorkflowID",
        "PeptideID",
        "UniqueSequenceID",
        "Sequence",
        "ModifiedSequence",
        "PsmAmbiguity",
        "MatchConfidence",
        "Modifications",
        "ParentProteinCount",
        "ParentProteinAccessions",
        "DeltaCn",
        "Rank",
        "SearchEngineRank",
        "ConcatenatedRank",
        "MissedCleavages",
        "Charge",
        "SpectrumFileName",
        "SpectrumFileId",
        "StudyFileId",
        "ExcludedBy",
        "Checked",
        "PeptidesMatched",
        "XCorr",
        "PercolatorqValue",
        "PercolatorPEP",
        "PercolatorSVMScore",
        "NumberOfProteinGroups",
        "MasterProteinAccessions",
        "PrecursorAbundance",
    ],
}

RELATION_TABLES = [
    "TargetProteinGroupsTargetProteins",
    "TargetProteinGroupsTargetPeptideGroups",
    "TargetProteinGroupsTargetPsms",
    "TargetPeptideGroupsTargetProteins",
    "TargetPsmsTargetPeptideGroups",
    "TargetPsmsTargetProteins",
]


def get_table_columns(cursor, table: str) -> list[str]:
    cursor.execute(f'PRAGMA table_info("{table}")')
    return [row[1] for row in cursor.fetchall()]


def export_table(cursor, table: str, desired_columns: list[str], out_dir: Path, prefix: str) -> dict:
    actual = get_table_columns(cursor, table)
    if not actual:
        return {"table": table, "status": "missing_table", "rows": 0, "output": ""}
    columns = [c for c in desired_columns if c in actual] or actual
    col_sql = ", ".join(f'"{c}"' for c in columns)
    cursor.execute(f'SELECT {col_sql} FROM "{table}"')
    out_path = out_dir / f"{prefix}_{table.lower()}.tsv.gz"
    ensure_dir(out_path.parent)
    n = 0
    with gzip.open(out_path, "wt") as out:
        out.write("\t".join(columns) + "\n")
        while True:
            rows = cursor.fetchmany(10000)
            if not rows:
                break
            for row in rows:
                out.write("\t".join("" if v is None else str(v) for v in row) + "\n")
                n += 1
    return {
        "table": table,
        "status": "exported",
        "rows": n,
        "output": str(out_path),
        "missing_columns": ";".join(c for c in desired_columns if c not in actual),
    }


def export_pdresult(pdresult: Path, out_dir: Path, prefix: str) -> list[dict]:
    ensure_dir(out_dir)
    conn = sqlite3.connect(f"file:{pdresult}?mode=ro", uri=True)
    try:
        cursor = conn.cursor()
        rows = []
        for table, columns in TABLE_FIELDS.items():
            rows.append(export_table(cursor, table, columns, out_dir, prefix))
        for table in RELATION_TABLES:
            rows.append(export_table(cursor, table, get_table_columns(cursor, table), out_dir, prefix))
        return rows
    finally:
        conn.close()
