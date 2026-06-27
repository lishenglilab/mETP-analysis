#!/usr/bin/env python3
"""Check full-analysis input manifest and configuration."""

from __future__ import annotations

import argparse
from pathlib import Path

import yaml

from utils.io_utils import read_tsv, write_tsv


REQUIRED_ROLES = [
    "search_u_protein_groups",
    "search_u_peptide_groups",
    "search_u_psms",
    "search_c_protein_groups",
    "search_c_peptide_groups",
    "search_c_psms",
    "search_c_abundance",
    "group_info",
    "uniprot_fasta",
    "tdorf_fasta",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=Path("config/example_config.yaml"))
    parser.add_argument("--manifest", type=Path, default=Path("config/input_file_manifest_template.tsv"))
    parser.add_argument("--output", type=Path, default=Path("results/tables/input_check_summary.tsv"))
    parser.add_argument("--allow-missing", action="store_true", help="Report missing inputs without returning a non-zero exit status.")
    args = parser.parse_args()

    config = yaml.safe_load(args.config.read_text()) if args.config.exists() else {}
    manifest = read_tsv(args.manifest)
    rows = []
    role_to_path = dict(zip(manifest["role"], manifest["path"]))
    for role in REQUIRED_ROLES:
        path_text = str(role_to_path.get(role, "")).strip()
        placeholder = path_text.startswith("/path/to") or not path_text
        exists = bool(path_text) and not placeholder and Path(path_text).exists()
        rows.append(
            {
                "role": role,
                "path": path_text,
                "exists": str(exists).upper(),
                "is_placeholder": str(placeholder).upper(),
                "required": "TRUE",
            }
        )
    for key, value in sorted((config or {}).items()):
        if isinstance(value, (str, int, float, bool)):
            rows.append({"role": f"config.{key}", "path": str(value), "exists": "", "is_placeholder": "", "required": "FALSE"})
    write_tsv(__import__("pandas").DataFrame(rows), args.output)
    missing = [r["role"] for r in rows if r["required"] == "TRUE" and r["exists"] != "TRUE"]
    if missing:
        print(f"[WARN] Missing or placeholder required inputs: {', '.join(missing)}")
        if not args.allow_missing:
            raise SystemExit(1)
    print(f"[DONE] Input check written to {args.output}")


if __name__ == "__main__":
    main()
