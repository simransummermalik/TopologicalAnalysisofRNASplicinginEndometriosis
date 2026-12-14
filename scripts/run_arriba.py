#!/usr/bin/env python3
"""Run a separate STAR + Arriba RNA-seq fusion-candidate workflow.

Use already cleaned paired FASTQ files. This produces a fusion-candidate table
and a dedicated STAR alignment; it does not alter Splice Girl junctions or
Hodge results. A reported fusion remains a candidate until reviewed.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def tool_version(path: str) -> str:
    result = subprocess.run([path, "--version"], capture_output=True, text=True, check=False, timeout=15)
    output = (result.stdout + result.stderr).strip()
    return "\n".join(output.splitlines()[:12]) or f"version command returned {result.returncode} without text"


def star_command(args: argparse.Namespace, star: str, output: Path) -> list[str]:
    command = [
        star,
        "--runThreadN", str(args.threads),
        "--genomeDir", str(args.star_index.resolve()),
        "--genomeLoad", "NoSharedMemory",
        "--readFilesIn", str(args.read1.resolve()), str(args.read2.resolve()),
    ]
    if args.read1.name.endswith((".gz", ".bgz")):
        command.extend(["--readFilesCommand", "zcat"])
    command.extend(
        [
            "--outFileNamePrefix", str(output / "star."),
            "--outSAMtype", "BAM", "Unsorted",
            "--outSAMunmapped", "Within",
            "--outBAMcompression", "0",
            "--outFilterMultimapNmax", "50",
            "--peOverlapNbasesMin", "10",
            "--alignSplicedMateMapLminOverLmate", "0.5",
            "--alignSJstitchMismatchNmax", "5", "-1", "5", "5",
            "--chimSegmentMin", "10",
            "--chimOutType", "WithinBAM", "HardClip",
            "--chimJunctionOverhangMin", "10",
            "--chimScoreDropMax", "30",
            "--chimScoreJunctionNonGTAG", "0",
            "--chimScoreSeparation", "1",
            "--chimSegmentReadGapMax", "3",
            "--chimMultimapNmax", "50",
        ]
    )
    return command


def run(args: argparse.Namespace) -> dict:
    if args.threads < 1:
        raise ValueError("threads must be positive")
    if not args.reference_build.strip():
        raise ValueError("reference-build must identify the supplied STAR index, FASTA, and GTF build")
    if args.min_free_gb < 0:
        raise ValueError("min-free-gb must be nonnegative")
    if args.read1.resolve() == args.read2.resolve():
        raise ValueError("read1 and read2 must be different files")
    if args.read1.name.endswith((".gz", ".bgz")) != args.read2.name.endswith((".gz", ".bgz")):
        raise ValueError("STAR requires both paired reads to use the same compression mode here")
    required = [
        args.read1, args.read2, args.gtf, args.fasta, args.blacklist,
        args.known_fusions, args.protein_domains,
    ]
    for path in required:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty input: {path}")
    if not (args.star_index / "genomeParameters.txt").is_file():
        raise ValueError(f"STAR index is missing genomeParameters.txt: {args.star_index}")
    if args.fusion_tags is not None and not args.fusion_tags.is_file():
        raise ValueError(f"fusion tag file does not exist: {args.fusion_tags}")
    output = args.output_dir.resolve()
    if output.exists():
        raise ValueError(f"refusing to overwrite existing output folder: {output}")
    for name in ("star", "arriba"):
        executable_path = shutil.which(getattr(args, name))
        if executable_path is None:
            raise ValueError(f"cannot find required executable: {getattr(args, name)}")
        setattr(args, name, executable_path)
    parent = output.parent
    while not parent.exists():
        parent = parent.parent
    free_gb = shutil.disk_usage(parent).free / (1024 ** 3)
    if free_gb < args.min_free_gb:
        raise ValueError(
            f"only {free_gb:.1f} GiB free at {parent}; requested minimum is {args.min_free_gb:.1f} GiB"
        )

    output.parent.mkdir(parents=True, exist_ok=True)
    output.mkdir()
    bam = output / "star.Aligned.out.bam"
    fusions = output / "fusions.tsv"
    discarded = output / "fusions.discarded.tsv"
    star_log = output / "star.command.log"
    arriba_log = output / "arriba.command.log"
    manifest_path = output / "run_manifest.json"
    tag_file = args.fusion_tags or args.known_fusions
    star_argv = star_command(args, args.star, output)
    arriba_argv = [
        args.arriba,
        "-x", str(bam),
        "-o", str(fusions),
        "-O", str(discarded),
        "-a", str(args.fasta.resolve()),
        "-g", str(args.gtf.resolve()),
        "-b", str(args.blacklist.resolve()),
        "-k", str(args.known_fusions.resolve()),
        "-t", str(tag_file.resolve()),
        "-p", str(args.protein_domains.resolve()),
    ]
    inputs = []
    for path in required + ([args.fusion_tags] if args.fusion_tags else []):
        inputs.append({"path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256(path)})
    index_inventory = [
        {"path": str(path.resolve()), "bytes": path.stat().st_size}
        for path in sorted(args.star_index.iterdir()) if path.is_file()
    ]
    record = {
        "pipeline": "Splice Girl separate STAR/Arriba fusion-candidate workflow",
        "status": "running",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "reference_build_declared_by_user": args.reference_build,
        "interpretation": (
            "Arriba output is a fusion-candidate list, not confirmation. This branch is separate from the Splice Girl Hodge graph."
        ),
        "read_input_policy": "paired cleaned FASTQ; trimming must be completed before this command",
        "tools": {
            "STAR": {"path": args.star, "version": tool_version(args.star)},
            "Arriba": {"path": args.arriba, "version": tool_version(args.arriba)},
        },
        "star_index": str(args.star_index.resolve()),
        "star_index_inventory": index_inventory,
        "inputs": inputs,
        "commands": {"STAR": star_argv, "Arriba": arriba_argv},
        "disk_preflight": {
            "checked_path": str(parent),
            "free_gib_before_run": round(free_gb, 3),
            "minimum_free_gib_requested": args.min_free_gb,
            "note": "This checks a user-selected reserve; STAR output size depends on the sample and is not guaranteed by this threshold.",
        },
    }
    manifest_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        with star_log.open("x", encoding="utf-8") as log:
            subprocess.run(star_argv, cwd=output, stdout=log, stderr=subprocess.STDOUT, check=True)
        if not bam.is_file() or not bam.stat().st_size:
            raise ValueError(f"STAR did not create a nonempty unsorted BAM: {bam}")
        if not (output / "star.Log.final.out").is_file():
            raise ValueError("STAR did not create Log.final.out; alignment status cannot be reviewed")
        with arriba_log.open("x", encoding="utf-8") as log:
            subprocess.run(arriba_argv, stdout=log, stderr=subprocess.STDOUT, check=True)
        for path in (fusions, discarded):
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Arriba did not create a nonempty output: {path}")
        record["outputs"] = [
            {"path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in (fusions, discarded, output / "star.Log.final.out", star_log, arriba_log)
        ]
        record["retained_alignment"] = {"path": str(bam.resolve()), "bytes": bam.stat().st_size}
        record["status"] = "complete"
    except BaseException as error:
        record.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error=str(error) or type(error).__name__,
            retained_files=sorted(path.name for path in output.iterdir() if path.is_file()),
        )
        raise
    finally:
        manifest_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--read1", type=Path, required=True, help="cleaned R1 FASTQ[.gz]")
    parser.add_argument("--read2", type=Path, required=True, help="cleaned R2 FASTQ[.gz]")
    parser.add_argument("--star-index", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True, help="matching genome assembly FASTA")
    parser.add_argument("--reference-build", required=True, help="declared build, e.g. GRCh38")
    parser.add_argument("--blacklist", type=Path, required=True)
    parser.add_argument("--known-fusions", type=Path, required=True)
    parser.add_argument("--fusion-tags", type=Path, help="optional Arriba tag file; defaults to known-fusions")
    parser.add_argument("--protein-domains", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True, help="new output folder")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--min-free-gb", type=float, default=20.0)
    parser.add_argument("--star", default="STAR")
    parser.add_argument("--arriba", default="arriba")
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print(f"Arriba fusion workflow error: {error}", file=sys.stderr)
        return 2
    print(f"Fusion candidates: {args.output_dir / 'fusions.tsv'}")
    print(f"Filtered Arriba records: {args.output_dir / 'fusions.discarded.tsv'}")
    print(f"STAR alignment retained for review: {args.output_dir / 'star.Aligned.out.bam'}")
    print("Review fusion evidence as a separate result; it is not a Hodge graph edge or a confirmed fusion.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
