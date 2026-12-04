#!/usr/bin/env python3
"""Compare two aligners' Splice Girl junction tables for the same sample.

This reports exact junction agreement and read-support differences. It does not
declare either aligner more accurate: real RNA-seq data do not provide a full
read-level truth set.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import statistics
import sys
from pathlib import Path


REQUIRED_COLUMNS = {"sample_id", "gene_id", "from", "to", "count"}
KEY_COLUMNS = ("gene_id", "from", "to")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_table(path: Path, sample_id: str) -> tuple[dict[tuple[str, ...], int], int]:
    """Load one sample's junction table, summing duplicate edge rows."""
    counts: dict[tuple[str, ...], int] = {}
    duplicate_rows = 0
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)) or not REQUIRED_COLUMNS.issubset(columns):
            raise ValueError(
                f"{path}: expected unique tab-separated columns "
                "sample_id, gene_id, from, to, count"
            )
        for line_number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{line_number}: wrong number of fields")
            if row["sample_id"] != sample_id:
                raise ValueError(
                    f"{path}:{line_number}: expected sample {sample_id!r}, "
                    f"found {row['sample_id']!r}"
                )
            key = tuple(row[column] for column in KEY_COLUMNS)
            if any(not value.strip() for value in key):
                raise ValueError(f"{path}:{line_number}: empty junction identity field")
            try:
                count = int(row["count"])
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: count must be an integer") from error
            if count < 0:
                raise ValueError(f"{path}:{line_number}: count cannot be negative")
            if key in counts:
                duplicate_rows += 1
            counts[key] = counts.get(key, 0) + count
    return counts, duplicate_rows


def pearson(left: list[int], right: list[int]) -> float | None:
    if len(left) < 2:
        return None
    left_mean = statistics.mean(left)
    right_mean = statistics.mean(right)
    left_ss = sum((value - left_mean) ** 2 for value in left)
    right_ss = sum((value - right_mean) ** 2 for value in right)
    if left_ss == 0 or right_ss == 0:
        return None
    covariance = sum(
        (a - left_mean) * (b - right_mean) for a, b in zip(left, right)
    )
    value = covariance / math.sqrt(left_ss * right_ss)
    return value


def compare(args: argparse.Namespace) -> dict:
    if args.output_dir.exists():
        raise ValueError(f"output directory already exists: {args.output_dir}")
    left_path = args.left.resolve()
    right_path = args.right.resolve()
    if left_path == right_path:
        raise ValueError("left and right inputs must be different files")

    left, left_duplicates = load_table(left_path, args.sample_id)
    right, right_duplicates = load_table(right_path, args.sample_id)
    left_keys, right_keys = set(left), set(right)
    shared = left_keys & right_keys
    union = left_keys | right_keys
    left_only = left_keys - right_keys
    right_only = right_keys - left_keys

    output = args.output_dir.resolve()
    output.mkdir(parents=True)
    with (output / "junction_comparison.tsv").open(
        "x", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ["sample_id", "gene_id", "from", "to", "status", "left_count", "right_count", "right_minus_left"]
        )
        for key in sorted(union):
            left_count = left.get(key, 0)
            right_count = right.get(key, 0)
            status = (
                "shared" if key in shared else "left_only" if key in left_only else "right_only"
            )
            writer.writerow(
                [args.sample_id, *key, status, left_count, right_count, right_count - left_count]
            )

    left_support = sum(left.values())
    right_support = sum(right.values())
    minimum_support = sum(min(left[key], right[key]) for key in shared)
    maximum_support = sum(max(left.get(key, 0), right.get(key, 0)) for key in union)
    common_left = [left[key] for key in sorted(shared)]
    common_right = [right[key] for key in sorted(shared)]
    common_differences = [abs(a - b) for a, b in zip(common_left, common_right)]

    summary = {
        "schema_version": 1,
        "sample_id": args.sample_id,
        "read_set_id": args.read_set_id,
        "reference_id": args.reference_id,
        "left_tool": {"name": args.left_name, "version": args.left_version},
        "right_tool": {"name": args.right_name, "version": args.right_version},
        "junction_key": list(KEY_COLUMNS),
        "inputs": {
            "left": {"path_name": left_path.name, "sha256": sha256(left_path)},
            "right": {"path_name": right_path.name, "sha256": sha256(right_path)},
        },
        "edge_counts": {
            "left": len(left),
            "right": len(right),
            "shared_exact": len(shared),
            "left_only": len(left_only),
            "right_only": len(right_only),
            "union": len(union),
            "exact_jaccard": len(shared) / len(union) if union else None,
        },
        "read_support": {
            "left_total": left_support,
            "right_total": right_support,
            "right_minus_left": right_support - left_support,
            "shared_edge_support_min_sum": minimum_support,
            "union_edge_support_max_sum": maximum_support,
            "support_weighted_jaccard": (
                minimum_support / maximum_support if maximum_support else None
            ),
            "common_edge_count_mae": (
                statistics.mean(common_differences) if common_differences else None
            ),
            "common_edge_count_pearson": pearson(common_left, common_right),
        },
        "duplicate_rows_summed": {"left": left_duplicates, "right": right_duplicates},
        "interpretation_limit": (
            "Agreement measures output concordance, not accuracy. Without a read-level "
            "truth set, neither exact overlap nor annotated-junction agreement establishes "
            "which aligner is correct. Counts are compared as supplied; this script does "
            "not normalize them or calculate Hodge statistics or p-values."
        ),
    }
    with (output / "comparison.json").open("x", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", type=Path, required=True, help="first Splice Girl junction TSV")
    parser.add_argument("--right", type=Path, required=True, help="second Splice Girl junction TSV")
    parser.add_argument("--left-name", required=True, help="first aligner/tool label")
    parser.add_argument("--right-name", required=True, help="second aligner/tool label")
    parser.add_argument("--left-version", default="not recorded")
    parser.add_argument("--right-version", default="not recorded")
    parser.add_argument("--sample-id", required=True, help="sample ID present in these tables")
    parser.add_argument("--read-set-id", required=True, help="run/accession used for both alignments")
    parser.add_argument("--reference-id", required=True, help="same genome/annotation/node-map label")
    parser.add_argument("--output-dir", type=Path, required=True, help="new output directory")
    args = parser.parse_args()
    try:
        summary = compare(args)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2
    edges = summary["edge_counts"]
    print(
        f"Compared {args.left_name} with {args.right_name} for {args.sample_id}: "
        f"{edges['shared_exact']} exact shared junctions; "
        f"{edges['left_only']} left-only; {edges['right_only']} right-only."
    )
    print(f"Summary: {args.output_dir / 'comparison.json'}")
    print(f"Per-junction table: {args.output_dir / 'junction_comparison.tsv'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
