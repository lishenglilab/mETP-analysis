"""Verify archived bytes or the pinned portable contents of an M5 replay."""
import csv
import hashlib
import io
from pathlib import Path


PORTABLE_COLUMNS = {"source_table_path"}
ROUND_TRIP_COLUMNS = {"event_collapsed_q_broader_run", "event_collapsed_plot_log2OR"}


def portable_digest(path):
    canonical = io.StringIO(newline="")
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        writer = csv.writer(canonical, delimiter="\t", lineterminator="\n")
        header = next(reader)
        writer.writerow(header)
        for row in reader:
            if len(row) != len(header):
                raise ValueError(f"Wrong field count in {path}")
            for index, column in enumerate(header):
                if column in PORTABLE_COLUMNS and row[index] not in ("", "NA"):
                    row[index] = "<archived-source-path>"
                if column in ROUND_TRIP_COLUMNS and row[index] not in ("", "NA"):
                    row[index] = float(row[index]).hex()
            writer.writerow(row)
    return hashlib.sha256(canonical.getvalue().encode("utf-8")).hexdigest()


def read_manifest(filename):
    return {path: digest for digest, path in (
        line.split(maxsplit=1) for line in Path(__file__).with_name(filename).read_text().splitlines()
    )}


def verify_sources(root):
    archived = read_manifest("plot_source.sha256")
    portable = read_manifest("plot_source_portable.sha256")
    if archived.keys() != portable.keys():
        raise ValueError("M5 source manifests disagree")
    for relative, digest in archived.items():
        source = root / relative
        if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            if portable_digest(source) != portable[relative]:
                raise ValueError(f"Mismatched corrected M5 source: {relative}")
