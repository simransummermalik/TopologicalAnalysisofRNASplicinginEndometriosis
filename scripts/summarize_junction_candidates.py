#!/usr/bin/env python3
"""Summarize recurring, graph-excluded junction evidence across completed runs.

This produces descriptive review tables only. Missing rows mean "not reported
at this run's minimum support"; they are not imputed as biological zeroes and
no significance test is performed.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

SHEET_COLUMNS = {"sample_id", "condition", "run_dir"}
CANDIDATE_COLUMNS = {
    "sample_id",
    "chromosome",
    "intron_start",
    "intron_end",
    "strand",
    "supporting_read_alignments",
    "map_status",
    "candidate_gene_ids",
}
KEY_COLUMNS = ("chromosome", "intron_start", "intron_end", "strand")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_samples(path: Path) -> list[dict]:
    rows: list[dict] = []
    seen: set[str] = set()
    base = path.resolve().parent
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if len(fields) != len(set(fields)) or not SHEET_COLUMNS.issubset(fields):
            raise ValueError(
                "sample sheet needs unique columns: sample_id, condition, run_dir"
            )
        for line_number, row in enumerate(reader, start=2):
            sample = (row.get("sample_id") or "").strip()
            condition = (row.get("condition") or "").strip()
            run_text = (row.get("run_dir") or "").strip()
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", sample):
                raise ValueError(f"{path}:{line_number}: invalid sample_id {sample!r}")
            if sample in seen:
                raise ValueError(f"{path}:{line_number}: duplicate sample_id {sample}")
            if condition not in {"case", "control"}:
                raise ValueError(
                    f"{path}:{line_number}: condition must be case or control"
                )
            if not run_text:
                raise ValueError(f"{path}:{line_number}: run_dir is empty")
            run_dir = (base / run_text).resolve()
            if not run_dir.is_dir():
                raise ValueError(f"{path}:{line_number}: run folder not found: {run_dir}")
            rows.append(
                {"sample_id": sample, "condition": condition, "run_dir": run_dir}
            )
            seen.add(sample)
    if not rows:
        raise ValueError("sample sheet has no sample rows")
    if not {row["condition"] for row in rows} == {"case", "control"}:
        raise ValueError("sample sheet must include at least one case and one control")
    return rows


def run_settings(run_dir: Path, sample_id: str) -> tuple[dict, dict[str, str]]:
    manifest_path = run_dir / "run_manifest.json"
    if not manifest_path.is_file():
        raise ValueError(f"{sample_id}: missing {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("status") != "complete":
        raise ValueError(f"{sample_id}: run manifest is not complete")
    if manifest.get("pipeline") != "Splice Girl Cleaver/HISAT2":
        raise ValueError(f"{sample_id}: expected a completed Cleaver/HISAT2 run")
    settings = manifest.get("settings", {})
    if settings.get("sample_id") != sample_id:
        raise ValueError(f"{sample_id}: run manifest sample_id does not match sample sheet")
    reference_hashes: dict[str, str] = {}
    inputs = {
        item.get("path"): item.get("sha256")
        for item in manifest.get("inputs", [])
        if item.get("path") and item.get("sha256")
    }
    commands = manifest.get("commands", [])
    for flag, label in (
        ("--gene-map", "gene_map"),
        ("--known-splicesite-infile", "splice_sites"),
    ):
        values = [
            command[index + 1]
            for command in commands
            for index, value in enumerate(command[:-1])
            if value == flag
        ]
        if len(values) != 1 or values[0] not in inputs:
            raise ValueError(f"{sample_id}: missing recorded checksum for {label}")
        reference_hashes[label] = inputs[values[0]]
    reference_hashes["hisat2_index"] = ";".join(
        sorted(
            value
            for input_path, value in inputs.items()
            if input_path.endswith((".ht2", ".ht2l"))
        )
    )
    if not reference_hashes["hisat2_index"]:
        raise ValueError(f"{sample_id}: no HISAT2 index checksums in run manifest")
    return settings, reference_hashes


def read_candidates(sample: dict) -> tuple[Path, list[dict]]:
    sample_id = sample["sample_id"]
    path = sample["run_dir"] / "junction_candidates.tsv"
    if not path.is_file():
        raise ValueError(
            f"{sample_id}: missing {path}; rerun preprocessing with the candidate-review output enabled"
        )
    rows: list[dict] = []
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not CANDIDATE_COLUMNS.issubset(reader.fieldnames):
            raise ValueError(f"{path}: unexpected junction candidate columns")
        for line_number, row in enumerate(reader, start=2):
            if row["sample_id"] != sample_id:
                raise ValueError(f"{path}:{line_number}: sample_id does not match sheet")
            try:
                start = int(row["intron_start"])
                end = int(row["intron_end"])
                support = int(row["supporting_read_alignments"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line_number}: invalid numeric field") from error
            if start < 1 or end < start or support < 1:
                raise ValueError(f"{path}:{line_number}: invalid coordinates/support")
            if row["strand"] not in {"1", "2"}:
                raise ValueError(f"{path}:{line_number}: strand must be 1 or 2")
            rows.append({**row, "intron_start": start, "intron_end": end, "supporting_read_alignments": support})
    return path, rows


def summarize(samples: list[dict], output_dir: Path) -> dict:
    if output_dir.exists():
        raise ValueError(f"output folder already exists; choose a new path: {output_dir}")
    baseline_settings = None
    baseline_reference = None
    sample_records = []
    observed: dict[tuple[str, int, int, str], dict] = {}
    long_rows: list[dict] = []
    for sample in samples:
        settings, reference = run_settings(sample["run_dir"], sample["sample_id"])
        comparable = {
            key: settings.get(key)
            for key in (
                "strandedness",
                "minimum_anchor",
                "minimum_unique_reads",
                "exclude_duplicates",
                "count_unit",
            )
        }
        if baseline_settings is None:
            baseline_settings, baseline_reference = comparable, reference
        elif comparable != baseline_settings or reference != baseline_reference:
            raise ValueError(
                f"{sample['sample_id']}: reference or junction settings differ across runs"
            )

        candidate_path, rows = read_candidates(sample)
        candidate_checksum = sha256(candidate_path)
        run_manifest = json.loads(
            (sample["run_dir"] / "run_manifest.json").read_text(encoding="utf-8")
        )
        recorded_outputs = {
            item.get("path"): item.get("sha256")
            for item in run_manifest.get("outputs", [])
            if isinstance(item, dict) and item.get("path") and item.get("sha256")
        }
        if recorded_outputs.get(str(candidate_path.resolve())) != candidate_checksum:
            raise ValueError(
                f"{sample['sample_id']}: candidate table checksum does not match the completed run manifest"
            )
        sample_records.append(
            {
                "sample_id": sample["sample_id"],
                "condition": sample["condition"],
                "candidate_table": str(candidate_path),
                "candidate_table_sha256": candidate_checksum,
                "reported_candidate_rows": len(rows),
            }
        )
        for row in rows:
            key = (row["chromosome"], row["intron_start"], row["intron_end"], row["strand"])
            item = observed.setdefault(
                key,
                {
                    "case_supports": {},
                    "control_supports": {},
                    "statuses": set(),
                    "gene_ids": set(),
                },
            )
            support_map = item[f"{sample['condition']}_supports"]
            support_map[sample["sample_id"]] = support_map.get(sample["sample_id"], 0) + row["supporting_read_alignments"]
            item["statuses"].add(row["map_status"])
            if row["candidate_gene_ids"] not in {"", "."}:
                item["gene_ids"].update(
                    gene_id for gene_id in row["candidate_gene_ids"].split(";") if gene_id
                )
            long_rows.append(
                {
                    **row,
                    "condition": sample["condition"],
                }
            )

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    output_dir.mkdir()
    long_path = output_dir / "junction_candidates.tsv"
    summary_path = output_dir / "candidate_recurrence.tsv"
    long_columns = [
        "sample_id",
        "condition",
        "chromosome",
        "intron_start",
        "intron_end",
        "strand",
        "supporting_read_alignments",
        "map_status",
        "candidate_gene_ids",
    ]
    with long_path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=long_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(long_rows)

    summary_columns = [
        *KEY_COLUMNS,
        "map_statuses",
        "candidate_gene_ids",
        "case_samples_reported",
        "case_samples_total",
        "case_support_sum_reported",
        "case_mean_support_per_reporting_sample",
        "control_samples_reported",
        "control_samples_total",
        "control_support_sum_reported",
        "control_mean_support_per_reporting_sample",
        "case_minus_control_mean_among_reporting_samples",
        "case_sample_support",
        "control_sample_support",
    ]
    case_total = sum(sample["condition"] == "case" for sample in samples)
    control_total = sum(sample["condition"] == "control" for sample in samples)
    summary_rows = []
    for key, item in observed.items():
        case_supports = item["case_supports"]
        control_supports = item["control_supports"]
        case_sum = sum(case_supports.values())
        control_sum = sum(control_supports.values())
        case_mean = case_sum / len(case_supports) if case_supports else None
        control_mean = control_sum / len(control_supports) if control_supports else None
        difference = (
            case_mean - control_mean
            if case_mean is not None and control_mean is not None
            else None
        )
        summary_rows.append(
            {
                **dict(zip(KEY_COLUMNS, key)),
                "map_statuses": ";".join(sorted(item["statuses"])),
                "candidate_gene_ids": ";".join(sorted(item["gene_ids"])) or ".",
                "case_samples_reported": len(case_supports),
                "case_samples_total": case_total,
                "case_support_sum_reported": case_sum,
                "case_mean_support_per_reporting_sample": (
                    f"{case_mean:.6f}" if case_mean is not None else "."
                ),
                "control_samples_reported": len(control_supports),
                "control_samples_total": control_total,
                "control_support_sum_reported": control_sum,
                "control_mean_support_per_reporting_sample": (
                    f"{control_mean:.6f}" if control_mean is not None else "."
                ),
                "case_minus_control_mean_among_reporting_samples": (
                    f"{difference:.6f}" if difference is not None else "."
                ),
                "case_sample_support": ";".join(
                    f"{sample}:{support}" for sample, support in sorted(case_supports.items())
                ) or ".",
                "control_sample_support": ";".join(
                    f"{sample}:{support}" for sample, support in sorted(control_supports.items())
                ) or ".",
            }
        )
    summary_rows.sort(
        key=lambda row: (
            -(row["case_samples_reported"] + row["control_samples_reported"]),
            -int(row["case_support_sum_reported"] + row["control_support_sum_reported"]),
            row["chromosome"],
            int(row["intron_start"]),
        )
    )
    with summary_path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary_rows)

    manifest = {
        "pipeline": "Splice Girl descriptive junction-candidate recurrence summary",
        "status": "complete",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "interpretation": (
            "Descriptive only. A missing candidate row means not reported at the run's "
            "minimum support; it is not a biological zero. No significance test is performed."
        ),
        "settings": baseline_settings,
        "reference_checksums": baseline_reference,
        "samples": sample_records,
        "candidate_events": len(summary_rows),
        "outputs": {
            str(long_path): sha256(long_path),
            str(summary_path): sha256(summary_path),
        },
    }
    manifest_path = output_dir / "run_manifest.json"
    with manifest_path.open("x", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
        handle.write("\n")
    return manifest


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--samples", type=Path, required=True, help="TSV with sample_id, condition, run_dir")
    parser.add_argument("--output-dir", type=Path, required=True, help="new output folder")
    args = parser.parse_args(argv)
    if not args.samples.is_file():
        parser.error(f"sample sheet does not exist: {args.samples}")
    try:
        manifest = summarize(load_samples(args.samples), args.output_dir.resolve())
    except (OSError, ValueError, KeyError, json.JSONDecodeError, csv.Error) as error:
        print(f"candidate summary error: {error}", file=sys.stderr)
        return 2
    print(f"Wrote descriptive candidate recurrence for {manifest['candidate_events']} junctions to {args.output_dir}")
    print(f"Long table: {args.output_dir / 'junction_candidates.tsv'}")
    print(f"Recurrence table: {args.output_dir / 'candidate_recurrence.tsv'}")
    print("No p-values were calculated; support is averaged only over samples where the event was reported.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
