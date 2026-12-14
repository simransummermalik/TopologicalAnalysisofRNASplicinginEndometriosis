#!/usr/bin/env python3
"""Run public Wave 2.3.0 with Cleaver-X trimming/counting and emit junctions.

The existing Cleaver/HISAT2 route remains the cohort workflow. Wave 2.3 does
not accept the project's annotated splice-site file, does not emit NH, and maps
paired mates independently. Optional HydraMPP Slurm mapping requires the
Splice Girl Wave 2.3 single-pass compatibility patch; this adapter records the
Wave-specific candidate rule and whether splice rescue was used.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shlex
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

from hisat2_pipeline import checksum, require_tools, save, versions
from filter_phix_pairs import index_files as phix_index_files
from pipeline_runtime import GIB, interruption_handlers, run_stage
from sam_junctions import count_junctions, write_junction_review
from strand_orientation import EXPECTED_READ1, review_message, summarize
from wave_sam_adapter import normalized_records

WAVE_REQUIRED_VERSION = (2, 3, 0)
WAVE_VERSION_RE = re.compile(r"(?<![0-9])([0-9]+)\.([0-9]+)\.([0-9]+)(?![0-9])")
WAVE_HYDRA_PATCH_MARKER = "Splice Girl Hydra single-pass splice patch"


def require_wave_version(hydra: bool = False) -> str:
    """Fail before creating outputs if the installed binary is not the adapter target."""
    executable = shutil.which("wave")
    if executable is None:
        raise ValueError("cannot find wave executable; install wave-aligner 2.3.0")
    version = subprocess.run(
        [executable, "--version"], capture_output=True, text=True,
        check=False, timeout=15,
    )
    version_text = (version.stdout + version.stderr).strip()
    match = WAVE_VERSION_RE.search(version_text)
    if version.returncode != 0 or match is None:
        raise ValueError(
            "could not identify Wave's version from `wave --version`; "
            "this adapter requires wave-aligner 2.3.0"
        )
    installed = tuple(int(part) for part in match.groups())
    if installed != WAVE_REQUIRED_VERSION:
        raise ValueError(
            f"Wave {'.'.join(map(str, installed))} is installed, but this adapter "
            "is pinned to wave-aligner 2.3.0; install it with `cargo install "
            "wave-aligner --version 2.3.0 --locked`"
        )
    if hydra:
        help_result = subprocess.run(
            [executable, "--help"], capture_output=True, text=True,
            check=False, timeout=15,
        )
        help_text = help_result.stdout + help_result.stderr
        if help_result.returncode != 0 or WAVE_HYDRA_PATCH_MARKER not in help_text:
            raise ValueError(
                "--hydra-slurm requires the optional Splice Girl-patched Wave 2.3.0 "
                "binary; the standard crates.io release supports single-node splice "
                "mode only. Build the exact patched source described in "
                "preprocessing/WAVE_GUIDE.md, then confirm `wave --help` shows: "
                f"{WAVE_HYDRA_PATCH_MARKER}"
            )
    return version_text


def free_space_budget(args) -> dict:
    input_bytes = sum(
        path.stat().st_size for path in (args.read1, args.read2) if path is not None
    )
    # Wave SAM files are temporary inputs to both junction and Cleaver-X gene
    # counting. The estimate covers temporary text alignments plus cleaned reads.
    multiplier = 13 if not args.skip_cleaning else 12
    if args.phix_index:
        # Allow for filtered read pairs and the temporary per-mate Bowtie2 hit files.
        multiplier += 2
    reserve = math.ceil(args.min_free_gb * GIB)
    parent = args.output_dir.resolve()
    while not parent.exists():
        parent = parent.parent
    if not parent.is_dir():
        raise ValueError(f"output parent is not a directory: {parent}")
    available = shutil.disk_usage(parent).free
    required = input_bytes * multiplier + reserve
    return {
        "filesystem_path": str(parent),
        "input_read_bytes": input_bytes,
        "output_multiplier": multiplier,
        "estimated_additional_bytes": input_bytes * multiplier,
        "reserve_bytes": reserve,
        "required_free_bytes": required,
        "available_free_bytes": available,
        "fits": available >= required,
        "basis": (
            "input size times a conservative temporary-SAM and cleaned-read estimate "
            "plus reserve; SAM files are removed after successful counting; estimate "
            "is not a guarantee"
        ),
    }


def require_budget(budget: dict) -> None:
    if not budget["fits"]:
        raise ValueError(
            f"not enough free space on {budget['filesystem_path']}: "
            f"{budget['available_free_bytes'] / GIB:.2f} GiB available; "
            f"estimated outputs plus reserve need "
            f"{budget['required_free_bytes'] / GIB:.2f} GiB"
        )


def wave_align_command(args, output: Path, reads: Path) -> list[str]:
    command = [
        "wave", "align", "-x", str(args.index.resolve()),
        "-p", "splice:sr", "-N", str(args.secondary_limit),
        "-t", str(args.threads), "--tmp-dir", str(output), str(reads.resolve()),
    ]
    if args.hydra_slurm:
        command.extend(
            [
                "--single-pass",
                "--hydra-slurm", args.hydra_slurm,
                "--hydra-cpus", str(args.hydra_cpus),
            ]
        )
    return command


def phix_screen_command(args, output: Path) -> list[str] | None:
    if not args.phix_index:
        return None
    read1 = args.read1.resolve() if args.skip_cleaning else output / "trimmed.R1.fastq.gz"
    read2 = args.read2.resolve() if args.skip_cleaning else output / "trimmed.R2.fastq.gz"
    return [
        sys.executable,
        str(Path(__file__).with_name("filter_phix_pairs.py")),
        "--read1", str(read1),
        "--read2", str(read2),
        "--index", str(args.phix_index),
        "--output1", str(output / "phix_filtered.R1.fastq.gz"),
        "--output2", str(output / "phix_filtered.R2.fastq.gz"),
        "--summary", str(output / "phix_filter.json"),
        "--workdir", str(output / "phix_screen_work"),
        "--threads", str(args.threads),
    ]


def rastqc_command(args, reads: list[Path], report_dir: Path) -> list[str]:
    """Build one RastQC report command for raw or cleaned reads."""
    return [
        "rastqc", "-t", str(args.threads), "--multiqc-json",
        "-o", str(report_dir), *(str(path.resolve()) for path in reads),
    ]


def rastqc_stage_commands(args, output: Path) -> list[tuple[str, list[str], Path]]:
    """Return optional raw-read and post-cleaning QC stages."""
    if not getattr(args, "with_rastqc", False):
        return []
    stages = [
        (
            "rastqc_input" if args.skip_cleaning else "rastqc_raw",
            [args.read1, *([args.read2] if args.read2 else [])],
            output / "qc" / ("input" if args.skip_cleaning else "raw"),
        )
    ]
    if not args.skip_cleaning:
        cleaned = [output / "trimmed.R1.fastq.gz"]
        if args.read2:
            cleaned.append(output / "trimmed.R2.fastq.gz")
        stages.append(("rastqc_post_cleaning", cleaned, output / "qc" / "post_cleaning"))
    if args.phix_index:
        filtered = [output / "phix_filtered.R1.fastq.gz", output / "phix_filtered.R2.fastq.gz"]
        stages.append(("rastqc_post_phix", filtered, output / "qc" / "post_phix"))
    return [
        (name, rastqc_command(args, reads, report_dir), report_dir)
        for name, reads, report_dir in stages
    ]


def rastqc_report_files(report_dir: Path) -> list[Path]:
    """Collect RastQC artifacts and fail if the command wrote no reports."""
    files = sorted(path for path in report_dir.rglob("*") if path.is_file())
    if not files:
        raise ValueError(f"RastQC completed without creating reports in {report_dir}")
    return files


def configuration(args) -> tuple[Path, list[list[str]], list[tuple[str, Path]]]:
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", args.sample_id):
        raise ValueError("sample ID must use letters, numbers, dot, hyphen, or underscore")
    for path in (args.read1, args.gene_map, args.index) + (
        (args.read2,) if args.read2 else ()
    ):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty input file: {path}")
    annotation = getattr(args, "annotation", None)
    if annotation is not None and (not annotation.is_file() or not annotation.stat().st_size):
        raise ValueError(f"missing or empty annotation GTF/GFF file: {annotation}")
    if args.read2 and args.read1.resolve() == args.read2.resolve():
        raise ValueError("read1 and read2 must be different files")
    if args.phix_index:
        if args.read2 is None:
            raise ValueError("pair-preserving PhiX filtering currently requires paired-end reads")
        phix_index_files(Path(args.phix_index))
    if args.threads < 1 or args.min_anchor < 1 or args.min_unique < 1:
        raise ValueError("threads, min-anchor, and min-unique must be positive")
    if args.secondary_limit < 1:
        raise ValueError("secondary-limit must be at least 1 for the Wave candidate rule")
    if args.min_mapq < 0:
        raise ValueError("min-mapq must be nonnegative")
    if not math.isfinite(args.min_free_gb) or args.min_free_gb < 0:
        raise ValueError("min-free-gb must be finite and nonnegative")
    if args.hydra_slurm is not None:
        if not args.hydra_slurm.strip():
            raise ValueError("hydra-slurm node list must not be empty")
        if args.hydra_cpus is None or args.hydra_cpus < 1:
            raise ValueError("--hydra-slurm requires a positive --hydra-cpus value")
    elif args.hydra_cpus is not None:
        raise ValueError("--hydra-cpus can only be used with --hydra-slurm")
    if args.read2 and args.strandedness not in {"unstranded", "FR", "RF"}:
        raise ValueError("paired reads require unstranded, FR, or RF strandedness")
    if not args.read2 and args.strandedness not in {"unstranded", "F", "R"}:
        raise ValueError("single-end reads require unstranded, F, or R strandedness")
    output = args.output_dir.resolve()
    if output.exists():
        raise ValueError(f"output folder already exists: {output}; choose a new folder")

    clean1 = args.read1.resolve() if args.skip_cleaning else output / "trimmed.R1.fastq.gz"
    clean2 = (
        args.read2.resolve() if args.skip_cleaning else output / "trimmed.R2.fastq.gz"
    ) if args.read2 else None
    align1 = output / "phix_filtered.R1.fastq.gz" if args.phix_index else clean1
    align2 = output / "phix_filtered.R2.fastq.gz" if args.phix_index else clean2
    commands = []
    if not args.skip_cleaning:
        clean = [
            "cleaver-x", "fastp", "-i", str(args.read1.resolve()), "-o", str(clean1),
            "-j", str(output / "fastp.json"),
        ]
        if args.read2:
            clean.extend(["-I", str(args.read2.resolve()), "-O", str(clean2), "-2"])
        commands.append(clean)

    mates = [("read1", align1)]
    if align2:
        mates.append(("read2", align2))
    for _, read in mates:
        commands.append(wave_align_command(args, output, read))
    return output, commands, mates


def print_plan(args, commands, budget) -> None:
    for name, command, report_dir in rastqc_stage_commands(
        args, args.output_dir.resolve()
    ):
        print(f"[{name}] " + shlex.join(command))
        print(f"# RastQC report directory: {report_dir}")
    offset = 0
    if not args.skip_cleaning:
        print("[clean] " + shlex.join(commands[0]))
        offset = 1
    phix_command = phix_screen_command(args, args.output_dir.resolve())
    if phix_command:
        print("[phix_screen; remove pair if either mate maps] " + shlex.join(phix_command))
    mates = ("read1", "read2") if args.read2 else ("read1",)
    for mate, command in zip(mates, commands[offset:]):
        sam_path = args.output_dir.resolve() / f"{args.sample_id}.{mate}.sam"
        print(f"[wave_{mate}; temporary SAM for junction + feature counts] " + shlex.join(command))
        print(f"# Wave SAM output: {sam_path}")
    for mate, command in feature_count_commands(args, mates, args.output_dir.resolve()):
        print(f"[feature_counts_{mate}] " + shlex.join(command))
    print(
        "[junctions] Wave primary records with no reported secondary and "
        f"MAPQ >= {args.min_mapq}; Wave-specific rule, not equivalent to NH:i:1"
    )
    print(
        f"# Disk preflight: {budget['available_free_bytes'] / GIB:.2f} GiB available; "
        f"{budget['required_free_bytes'] / GIB:.2f} GiB estimated including reserve; "
        f"{'fits' if budget['fits'] else 'INSUFFICIENT'}"
    )
    if args.hydra_slurm:
        print(
            "# HydraMPP Slurm mode uses Wave single-pass splice mapping; "
            "the two-pass junction-rescue step is omitted."
        )
    else:
        print("# HydraMPP is off; Wave runs its default two-pass splice mode.")


def run_wave_to_sam(
    output: Path,
    mate: str,
    command: list[str],
    sam_path: Path,
    stages: list[dict],
    persist,
    reserve_bytes: int,
) -> None:
    """Run Wave once and retain its SAM temporarily for both count outputs."""
    free = shutil.disk_usage(output).free
    if free < reserve_bytes:
        raise ValueError(
            f"disk reserve reached before Wave {mate}: {free / GIB:.2f} GiB free; "
            f"reserve {reserve_bytes / GIB:.2f} GiB"
        )
    log_path = output / f"wave_{mate}.log"
    stage = {
        "name": f"wave_{mate}", "command": command, "status": "running",
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "free_bytes_before": free, "log": log_path.name,
        "temporary_sam": sam_path.name,
    }
    stages.append(stage)
    persist()
    process = None
    try:
        with log_path.open("wb") as log, sam_path.open("x", encoding="utf-8") as sam:
            process = subprocess.Popen(
                command, cwd=output, stdout=sam, stderr=log, start_new_session=True
            )
            stage["pid"] = process.pid
            persist()
            code = process.wait()
            stage["return_code"] = code
            if code:
                raise ValueError(
                    f"Wave {mate} alignment failed with exit code {code}; see {log_path}"
                )
        if not sam_path.is_file() or not sam_path.stat().st_size:
            raise ValueError(f"Wave produced an empty SAM file: {sam_path}")
        stage["status"] = "complete"
    except BaseException as error:
        if process is not None and process.poll() is None:
            process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
        stage.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error=str(error) or type(error).__name__,
            return_code=process.poll() if process is not None else None,
        )
        raise
    finally:
        stage["finished_utc"] = datetime.now(timezone.utc).isoformat()
        persist()


def wave_sam_records(
    mates: list[tuple[str, Path]],
    sam_paths: dict[str, Path],
    min_mapq: int,
    adapter_metrics: dict[str, Counter],
) -> Iterator[str]:
    """Yield normalized records from the temporary per-mate Wave SAM files."""
    for mate, _ in mates:
        with sam_paths[mate].open(encoding="utf-8") as handle:
            yield from normalized_records(handle, mate, min_mapq, adapter_metrics[mate])


def feature_count_commands(
    args, mates: list[tuple[str, Path]], output: Path
) -> list[tuple[str, list[str]]]:
    annotation = getattr(args, "annotation", None)
    if annotation is None:
        raise ValueError("--annotation is required for Cleaver-X feature counting")
    strand_by_mate = feature_strands(args, mates)

    commands = []
    for mate, _ in mates:
        command = [
            "cleaver-x", "count", str((output / f"{args.sample_id}.{mate}.sam").resolve()),
            "--annotation", str(annotation.resolve()),
            "--output", str(output / f"feature_counts.{mate}.tsv"),
            "--feature-type", "exon", "--group-by", "gene_id",
            "--stranded", str(strand_by_mate[mate]),
            "--min-mapq", str(args.min_mapq), "--threads", str(args.threads),
        ]
        commands.append((mate, command))
    return commands


def feature_strands(args, mates: list[tuple[str, Path]]) -> dict[str, int]:
    """Map each independently aligned mate to Cleaver-X's 0/1/2 strand mode."""
    if args.strandedness == "unstranded":
        return {mate: 0 for mate, _ in mates}
    if len(mates) == 1:
        return {"read1": 1 if args.strandedness == "F" else 2}

    # For FR, read1 is sense and read2 antisense. For RF, that is reversed.
    read1_mode = 1 if args.strandedness == "FR" else 2
    return {"read1": read1_mode, "read2": 3 - read1_mode}


def write_junctions(path: Path, sample_id: str, counts: dict) -> None:
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "gene_id", "from", "to", "count"])
        writer.writerows((sample_id, *edge, count) for edge, count in sorted(counts.items()))


def wave_strand_check(stats: dict, strandedness: str) -> dict:
    if strandedness not in EXPECTED_READ1:
        return {"status": "not_checked", "strandedness": strandedness}
    orientation = stats.get("strand_orientation", {})
    counts = Counter(
        {
            key: orientation.get(key, 0)
            for key in (
                "read1_sense", "read1_antisense", "read2_sense",
                "read2_antisense", "unpaired_sense", "unpaired_antisense",
            )
        }
    )
    return summarize(counts, strandedness)


def run(args) -> None:
    output, commands, mates = configuration(args)
    budget = free_space_budget(args)
    if args.command == "plan":
        print_plan(args, commands, budget)
        return
    require_budget(budget)
    # Cleaver-X is required even when trimming is skipped because featureCounts
    # output is part of every Wave run.
    tools = ["wave", "cleaver-x"]
    if args.phix_index:
        tools.append("bowtie2")
    if getattr(args, "with_rastqc", False):
        tools.append("rastqc")
    require_tools(tools)
    require_wave_version(hydra=args.hydra_slurm is not None)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.mkdir()

    stages: list[dict] = []
    record = {
        "pipeline": "Splice Girl optional Wave 2.3 splice-aware pilot",
        "status": "running",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "commands": commands,
        "disk_preflight": budget,
        "inputs": [],
        "stages": stages,
        "rastqc_reports": [],
        "settings": {
            "sample_id": args.sample_id,
            "strandedness": args.strandedness,
            "minimum_anchor": args.min_anchor,
            "minimum_junction_support": args.min_unique,
            "cleaning_skipped": args.skip_cleaning,
            "phix_filter": {
                "enabled": args.phix_index is not None,
                "policy": "remove the pair if either mate independently aligns to PhiX",
                "index_prefix": str(args.phix_index) if args.phix_index else None,
            },
            "rastqc": {
                "enabled": getattr(args, "with_rastqc", False),
                "raw_reads_checked": (
                    getattr(args, "with_rastqc", False) and not args.skip_cleaning
                ),
                "supplied_reads_checked_without_cleaning": (
                    getattr(args, "with_rastqc", False) and args.skip_cleaning
                ),
                "post_cleaning_reads_checked": (
                    getattr(args, "with_rastqc", False) and not args.skip_cleaning
                ),
                "post_cleaning_check_skipped_because_cleaning_is_skipped": (
                    getattr(args, "with_rastqc", False) and args.skip_cleaning
                ),
            },
            "gene_feature_counts": {
                "enabled": True,
                "feature_type": "exon",
                "group_by": "gene_id",
                "strandedness_by_mate": feature_strands(args, mates),
                "minimum_mapq": args.min_mapq,
                "count_unit": (
                    "per-read alignment counts; Wave maps mates independently, so "
                    "mate files are counted separately and are not fragment counts"
                ),
                "assignment_policy": (
                    "Cleaver-X feature-count rules from raw Wave SAM; this is separate "
                    "from Splice Girl's no-reported-secondary junction filter"
                ),
                "annotation": str(args.annotation.resolve()),
            },
            "aligner_preset": "splice:sr",
            "maximum_reported_secondary_alignments": args.secondary_limit,
            "minimum_mapq": args.min_mapq,
            "hydrampp": {
                "used": args.hydra_slurm is not None,
                "mode": "slurm" if args.hydra_slurm is not None else "off",
                "nodelist": args.hydra_slurm,
                "cpus_per_node": args.hydra_cpus,
                "splice_pass": (
                    "single-pass" if args.hydra_slurm is not None else "two-pass"
                ),
                "rescue_pass_used": args.hydra_slurm is None,
            },
            "uniqueness_policy": (
                "Wave primary with no secondary emitted within the configured "
                "secondary limit and MAPQ at or above the configured threshold; "
                "not exhaustive uniqueness and not equivalent to HISAT2 NH:i:1"
            ),
            "known_splice_annotation_passed_to_aligner": False,
            "alignment_sam_retained_after_success": False,
            "alignment_sam_temporary": True,
            "count_unit": "primary read alignments",
        },
        "tools": {},
    }
    manifest = output / "run_manifest.json"
    save(manifest, record)
    persist = lambda: save(manifest, record)
    try:
        record["tools"] = versions(tools)
        read_paths = [args.read1, *([args.read2] if args.read2 else [])]
        if args.phix_index:
            read_paths.extend(phix_index_files(Path(args.phix_index)))
        record["inputs"] = [
            checksum(path)
            for path in [*read_paths, args.gene_map, args.index, args.annotation]
        ]
        phix_command = phix_screen_command(args, output)
        if phix_command:
            record["phix_screen_command"] = phix_command
        record["feature_count_commands"] = [
            {"mate": mate, "command": command}
            for mate, command in feature_count_commands(args, mates, output)
        ]
        qc_commands = rastqc_stage_commands(args, output)
        record["rastqc_commands"] = [
            {"stage": name, "command": command, "report_dir": str(report_dir)}
            for name, command, report_dir in qc_commands
        ]
        for _, _, report_dir in qc_commands:
            report_dir.mkdir(parents=True, exist_ok=True)
        qc_index = 0
        if qc_commands:
            run_stage(
                qc_commands[0][0], [qc_commands[0][1]], output,
                budget["reserve_bytes"], stages, persist,
            )
            record["rastqc_reports"].extend(
                checksum(path) for path in rastqc_report_files(qc_commands[0][2])
            )
            persist()
            qc_index = 1
        if not args.skip_cleaning:
            run_stage(
                "clean", [commands[0]], output, budget["reserve_bytes"], stages, persist
            )
            if qc_index < len(qc_commands) and qc_commands[qc_index][0] == "rastqc_post_cleaning":
                run_stage(
                    qc_commands[qc_index][0], [qc_commands[qc_index][1]], output,
                    budget["reserve_bytes"], stages, persist,
                )
                record["rastqc_reports"].extend(
                    checksum(path) for path in rastqc_report_files(qc_commands[qc_index][2])
                )
                persist()
                qc_index += 1

        if phix_command:
            run_stage(
                "phix_screen", [phix_command], output,
                budget["reserve_bytes"], stages, persist,
            )
            summary_path = output / "phix_filter.json"
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            if summary.get("status") != "complete" or not summary.get("input_pairs"):
                raise ValueError(f"PhiX screen did not produce a complete pair summary: {summary_path}")
            for path in (output / "phix_filtered.R1.fastq.gz", output / "phix_filtered.R2.fastq.gz"):
                if not path.is_file() or not path.stat().st_size:
                    raise ValueError(f"PhiX screen did not create nonempty paired output: {path}")
            record["phix_filter"] = checksum(summary_path)
            persist()
            if qc_index < len(qc_commands) and qc_commands[qc_index][0] == "rastqc_post_phix":
                run_stage(
                    qc_commands[qc_index][0], [qc_commands[qc_index][1]], output,
                    budget["reserve_bytes"], stages, persist,
                )
                record["rastqc_reports"].extend(
                    checksum(path) for path in rastqc_report_files(qc_commands[qc_index][2])
                )
                persist()
                qc_index += 1

        metrics = {mate: Counter() for mate, _ in mates}
        sam_paths = {
            mate: output / f"{args.sample_id}.{mate}.sam" for mate, _ in mates
        }
        alignment_commands = commands[1:] if not args.skip_cleaning else commands
        for (mate, _), command in zip(mates, alignment_commands):
            run_wave_to_sam(
                output,
                mate,
                command,
                sam_paths[mate],
                stages,
                persist,
                budget["reserve_bytes"],
            )

        feature_outputs = []
        for mate, command in feature_count_commands(args, mates, output):
            run_stage(
                f"feature_counts_{mate}", [command], output,
                budget["reserve_bytes"], stages, persist,
            )
            for count_output in (
                output / f"feature_counts.{mate}.tsv",
                output / f"feature_counts.{mate}.tsv.summary",
            ):
                if not count_output.is_file() or not count_output.stat().st_size:
                    raise ValueError(
                        f"Cleaver-X did not create a nonempty feature-count output: "
                        f"{count_output}"
                    )
                feature_outputs.append(count_output)

        records = wave_sam_records(mates, sam_paths, args.min_mapq, metrics)
        review_counts = Counter()
        review_gene_ids = defaultdict(set)
        try:
            counts, stats = count_junctions(
                records,
                args.gene_map,
                args.sample_id,
                args.min_anchor,
                args.min_unique,
                args.exclude_duplicates,
                uniqueness_tag="ZU",
                uniqueness_policy=(
                    "Wave-specific: no secondary record emitted for the query at "
                    f"-N {args.secondary_limit}, and primary MAPQ >= {args.min_mapq}; "
                    "not exhaustive uniqueness and not equivalent to NH:i:1"
                ),
                review_counts=review_counts,
                review_gene_ids=review_gene_ids,
            )
        finally:
            records.close()

        stats["aligner"] = "Wave"
        stats["aligner_version"] = record["tools"]["wave"]["version_output"]
        stats["wave_candidate_filter"] = {
            mate: dict(counts) for mate, counts in metrics.items()
        }
        stats["known_splice_annotation_passed_to_aligner"] = False
        stats["hydrampp_used"] = args.hydra_slurm is not None
        stats["strand_orientation"] = dict(stats["strand_orientation"])
        record["strand_check"] = wave_strand_check(stats, args.strandedness)
        if record["strand_check"]["status"] in {"hold_for_review", "no_read1_records"}:
            print(
                "WARNING: strand check did not pass; this Wave sample should be held "
                f"for review ({review_message(record['strand_check'])}).",
                file=sys.stderr,
            )

        qc_path = output / "junction_qc.json"
        with qc_path.open("x", encoding="utf-8") as handle:
            json.dump(stats, handle, indent=2, sort_keys=True)
            handle.write("\n")
        candidate_path = output / "junction_candidates.tsv"
        write_junction_review(
            candidate_path,
            args.sample_id,
            review_counts,
            review_gene_ids,
            args.min_unique,
        )
        if not counts:
            raise ValueError(
                f"no eligible annotated junctions passed; inspect {qc_path}, the "
                "Wave-specific uniqueness policy, XS tags, annotation and anchor settings"
            )
        junctions = output / "junctions.tsv"
        write_junctions(junctions, args.sample_id, counts)
        record["outputs"] = [
            checksum(junctions), checksum(candidate_path), checksum(qc_path),
            *(checksum(path) for path in feature_outputs),
        ]
        if qc_commands:
            if not record["rastqc_reports"]:
                raise ValueError("RastQC completed without creating report files")
            record["outputs"].extend(record["rastqc_reports"])
        if record.get("outputs") is None:
            record["outputs"] = []
        if args.phix_index:
            record["outputs"].extend(
                checksum(path)
                for path in (
                    output / "phix_filtered.R1.fastq.gz",
                    output / "phix_filtered.R2.fastq.gz",
                    output / "phix_filter.json",
                )
            )
        if not args.skip_cleaning:
            fastp_qc = output / "fastp.json"
            if not fastp_qc.is_file() or fastp_qc.stat().st_size == 0:
                raise ValueError(f"missing Cleaver-X fastp QC output: {fastp_qc}")
            record["outputs"].extend(
                checksum(path)
                for path in [
                    fastp_qc,
                    output / "trimmed.R1.fastq.gz",
                    *([output / "trimmed.R2.fastq.gz"] if args.read2 else []),
                ]
            )
        for sam_path in sam_paths.values():
            sam_path.unlink()
        record["temporary_alignment_files"] = {
            "files": [path.name for path in sam_paths.values()],
            "removed_after_junction_and_feature_counting": True,
        }
        record["strand_check"] = wave_strand_check(stats, args.strandedness)
        record["status"] = "complete"
    except BaseException as error:
        record.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error=str(error) or type(error).__name__,
            retained_files=sorted(
                path.name for path in output.iterdir() if path.is_file() and path != manifest
            ),
        )
        raise
    finally:
        save(manifest, record)
    print(f"Splice Girl Wave junction input: {output / 'junctions.tsv'}")
    print(f"Junctions for annotation review: {output / 'junction_candidates.tsv'}")
    for mate, _ in mates:
        print(f"Cleaver-X {mate} gene counts: {output / f'feature_counts.{mate}.tsv'}")
        print(
            f"Cleaver-X {mate} assignment summary: "
            f"{output / f'feature_counts.{mate}.tsv.summary'}"
        )


def build_index(args) -> None:
    if not args.reference.is_file() or args.reference.stat().st_size == 0:
        raise ValueError(f"missing or empty reference FASTA: {args.reference}")
    if args.threads < 1:
        raise ValueError("threads must be positive")
    output = args.output.resolve()
    log_path = output.with_suffix(output.suffix + ".index.log")
    manifest = output.with_suffix(output.suffix + ".manifest.json")
    if output.exists() or manifest.exists() or log_path.exists():
        raise ValueError("Wave index output already exists; choose a new output filename")
    command = [
        "wave", "index", "-r", str(args.reference.resolve()),
        "-o", str(output), "-t", str(args.threads),
    ]
    if args.command == "plan-index":
        print(shlex.join(command))
        return
    require_tools(["wave"])
    require_wave_version()
    output.parent.mkdir(parents=True, exist_ok=True)
    record = {
        "pipeline": "Splice Girl Wave 2.3 reference index preparation",
        "status": "running",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "command": command,
        "input": checksum(args.reference),
        "tools": versions(["wave"]),
    }
    save(manifest, record)
    try:
        with log_path.open("wb") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        if not output.is_file() or not output.stat().st_size:
            raise ValueError(f"Wave did not create a nonempty index: {output}")
        record["output"] = checksum(output)
        record["status"] = "complete"
    except BaseException as error:
        record.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error=str(error) or type(error).__name__,
        )
        raise
    finally:
        save(manifest, record)
    print(f"Wave index saved: {output}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    check_parser = sub.add_parser(
        "check", help="check external Wave and Cleaver-X commands"
    )
    check_parser.add_argument(
        "--skip-cleaning", action="store_true",
        help="note that trimming is skipped; Cleaver-X is still required for gene counts",
    )
    check_parser.add_argument(
        "--with-rastqc", action="store_true",
        help="also check that RastQC is installed",
    )
    check_parser.add_argument(
        "--with-phix", action="store_true",
        help="also check that Bowtie2 is installed for optional paired PhiX screening",
    )
    for action in ("plan-index", "index"):
        item = sub.add_parser(action)
        item.add_argument("--reference", type=Path, required=True)
        item.add_argument("--output", type=Path, required=True, help="new .wav2 index filename")
        item.add_argument("--threads", type=int, default=2)
    for action in ("plan", "run"):
        item = sub.add_parser(action)
        item.add_argument("--sample-id", required=True)
        item.add_argument("--read1", type=Path, required=True)
        item.add_argument("--read2", type=Path)
        item.add_argument("--index", type=Path, required=True)
        item.add_argument("--gene-map", type=Path, required=True)
        item.add_argument(
            "--annotation", type=Path, required=True,
            help="matching GTF/GFF used by Cleaver-X gene-level exon counting",
        )
        item.add_argument("--output-dir", type=Path, required=True)
        item.add_argument(
            "--strandedness", choices=["unstranded", "F", "R", "FR", "RF"], required=True
        )
        item.add_argument("--threads", type=int, default=2)
        item.add_argument("--min-anchor", type=int, default=8)
        item.add_argument("--min-unique", type=int, default=1)
        item.add_argument(
            "--secondary-limit", type=int, default=1,
            help="Wave -N cap; any emitted secondary makes that query ineligible",
        )
        item.add_argument(
            "--min-mapq", type=int, default=20,
            help="minimum Wave MAPQ for the Wave-specific candidate rule",
        )
        item.add_argument("--skip-cleaning", action="store_true")
        item.add_argument(
            "--phix-index",
            type=Path,
            help=(
                "optional Bowtie2 PhiX index prefix; removes both mates if either mate aligns"
            ),
        )
        item.add_argument(
            "--with-rastqc", action="store_true",
            help=(
                "QC supplied reads and, when cleaning is enabled, the reads "
                "after Cleaver-X cleaning"
            ),
        )
        item.add_argument("--exclude-duplicates", action="store_true")
        item.add_argument("--min-free-gb", type=float, default=2.0)
        item.add_argument(
            "--hydra-slurm",
            help=(
                "experimental multi-node splice mode; requires the custom Wave 2.3.0 "
                "patch and omits two-pass junction rescue"
            ),
        )
        item.add_argument(
            "--hydra-cpus", type=int,
            help="CPUs per Slurm node; required with --hydra-slurm",
        )
    args = parser.parse_args(argv)
    try:
        if args.command == "check":
            tools = ["wave", "cleaver-x"]
            if args.with_rastqc:
                tools.append("rastqc")
            if args.with_phix:
                tools.append("bowtie2")
            require_tools(tools)
            require_wave_version()
            print(json.dumps(versions(tools), indent=2))
            print(
                "Published Wave 2.3.0 is ready for single-node splice mode. "
                "Optional HydraMPP splice mode requires the separate Splice Girl "
                "patch; see preprocessing/WAVE_GUIDE.md."
            )
            if args.skip_cleaning:
                print("Read trimming will be skipped; Cleaver-X is still required for feature counts.")
        elif args.command in {"plan-index", "index"}:
            build_index(args)
        else:
            with interruption_handlers():
                run(args)
    except KeyboardInterrupt as error:
        print(f"error: Wave preprocessing interrupted: {error}", file=sys.stderr)
        return 130
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
