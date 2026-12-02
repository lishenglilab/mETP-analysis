#!/usr/bin/env python3
"""Extract core Proteome Discoverer target tables from .pdResult SQLite files.

This step is optional when users already have PD export tables. The release
does not bundle .pdResult files.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from utils.io_utils import write_tsv
from utils.pd_export_utils import export_pdresult


def maybe_export(path: Path | None, out_dir: Path, prefix: str) -> list[dict]:
    if path is None:
        return [{"input": prefix, "status": "not_requested", "table": "", "rows": "", "output": ""}]
    if not path.exists():
        return [{"input": prefix, "status": "missing_pdresult", "table": "", "rows": "", "output": str(path)}]
    rows = export_pdresult(path, out_dir, prefix)
    for row in rows:
        row["input"] = prefix
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search-u-pdresult", type=Path, default=None)
    parser.add_argument("--search-c-pdresult", type=Path, default=None)
    parser.add_argument("--out-dir", type=Path, default=Path("results/pd_exports"))
    parser.add_argument("--allow-missing", action="store_true", help="Write a status log instead of failing when pdResult files are absent.")
    args = parser.parse_args()

    rows = []
    rows.extend(maybe_export(args.search_u_pdresult, args.out_dir, "search_u"))
    rows.extend(maybe_export(args.search_c_pdresult, args.out_dir, "search_c"))
    write_tsv(pd.DataFrame(rows), args.out_dir / "pdresult_export_status.tsv")
    missing = [r for r in rows if r.get("status") == "missing_pdresult"]
    if missing and not args.allow_missing:
        raise SystemExit("Missing pdResult input(s). Use --allow-missing or provide PD export tables.")
    print(f"[DONE] pdResult extraction status written to {args.out_dir / 'pdresult_export_status.tsv'}")


if __name__ == "__main__":
    main()
