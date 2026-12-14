#!/usr/bin/env python3
"""Annotate an existing VCF with fastVEP and write a provenance manifest.

This command annotates variants already called elsewhere. It does not call
variants from FASTQ, BAM, or splice-junction data.
"""

from __future__ import annotations

import argparse
import gzip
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


def vcf_header(path: Path) -> list[str]:
    opener = gzip.open if path.name.endswith((".gz", ".bgz")) else open
    seen_chrom = False
    headers: list[str] = []
    with opener(path, "rt", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if line.startswith("##"):
                headers.append(line.rstrip("\r\n"))
                continue
            if line.startswith("#CHROM\t"):
                seen_chrom = True
                break
            if not line.startswith("#"):
                raise ValueError(f"{path}:{line_number}: VCF data precedes #CHROM header")
    if not any(line.startswith("##fileformat=VCF") for line in headers) or not seen_chrom:
        raise ValueError(f"{path}: expected a VCF fileformat line and #CHROM header")
    return headers


def capture_version(executable: str) -> str:
    result = subprocess.run(
        [executable, "--version"], capture_output=True, text=True, check=False, timeout=15
    )
    text = (result.stdout + result.stderr).strip()
    return "\n".join(text.splitlines()[:12]) or f"version command returned {result.returncode} without text"


def run(args: argparse.Namespace) -> dict:
    for path in (args.input_vcf, args.gff3, args.fasta):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty input: {path}")
    if args.input_vcf.resolve() == args.output.resolve():
        raise ValueError("input and output VCF paths must differ")
    if args.output.suffix != ".vcf":
        raise ValueError("output must be an uncompressed .vcf file")
    if args.log.resolve() in {args.output.resolve(), args.input_vcf.resolve()}:
        raise ValueError("log path must differ from both input and output VCF paths")
    if args.sa_dir is not None and not args.sa_dir.is_dir():
        raise ValueError(f"supplementary annotation folder does not exist: {args.sa_dir}")
    if args.output.exists():
        raise ValueError(f"refusing to overwrite existing output: {args.output}")

    source_headers = vcf_header(args.input_vcf)
    if args.reference_build.strip() == "":
        raise ValueError("reference-build must identify the VCF, GFF3, and FASTA build")
    executable = shutil.which(args.fastvep)
    if executable is None:
        raise ValueError(f"cannot find fastVEP executable: {args.fastvep}")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.log.parent.mkdir(parents=True, exist_ok=True)
    manifest_path = args.output.with_name(args.output.name + ".run_manifest.json")
    if manifest_path.exists():
        raise ValueError(f"refusing to overwrite existing manifest: {manifest_path}")
    partial = args.output.with_name(args.output.stem + ".partial.vcf")
    if partial.exists():
        raise ValueError(f"partial output already exists; inspect before retrying: {partial}")

    command = [
        executable,
        "annotate",
        "--input",
        str(args.input_vcf.resolve()),
        "--output",
        str(partial.resolve()),
        "--gff3",
        str(args.gff3.resolve()),
        "--fasta",
        str(args.fasta.resolve()),
        "--output-format",
        "vcf",
        "--hgvs",
    ]
    if args.sa_dir is not None:
        command.extend(["--sa-dir", str(args.sa_dir.resolve())])
    record = {
        "pipeline": "Splice Girl fastVEP variant consequence annotation",
        "status": "running",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "reference_build_declared_by_user": args.reference_build,
        "interpretation": (
            "Annotates variants present in the input VCF. This workflow does not call variants or fusions."
        ),
        "command": command,
        "fastvep_path": executable,
        "fastvep_version": capture_version(executable),
        "inputs": [
            {"path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in (args.input_vcf, args.gff3, args.fasta)
        ],
        "supplementary_annotation_directory": (
            str(args.sa_dir.resolve()) if args.sa_dir is not None else None
        ),
        "input_vcf_header_lines": source_headers,
    }
    manifest_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    try:
        with args.log.open("x", encoding="utf-8") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        if not partial.is_file() or partial.stat().st_size == 0:
            raise ValueError(f"fastVEP did not create a nonempty VCF: {partial}")
        headers = vcf_header(partial)
        if not any(line.startswith("##INFO=<ID=CSQ") for line in headers):
            raise ValueError("fastVEP output is missing the VCF CSQ consequence header")
        partial.rename(args.output)
        record["outputs"] = [
            {"path": str(args.output.resolve()), "bytes": args.output.stat().st_size, "sha256": sha256(args.output)},
            {"path": str(args.log.resolve()), "bytes": args.log.stat().st_size, "sha256": sha256(args.log)},
        ]
        record["status"] = "complete"
    except BaseException as error:
        partial.unlink(missing_ok=True)
        record.update(
            status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
            error=str(error) or type(error).__name__,
        )
        raise
    finally:
        manifest_path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return record


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--input-vcf", type=Path, required=True)
    parser.add_argument("--gff3", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--reference-build", required=True, help="declared build, e.g. GRCh38")
    parser.add_argument("--output", type=Path, required=True, help="new, uncompressed .vcf path")
    parser.add_argument("--log", type=Path, required=True, help="new log file path")
    parser.add_argument("--sa-dir", type=Path, help="optional FastVEP supplementary annotation database folder")
    parser.add_argument("--fastvep", default="fastvep", help="fastVEP executable name or path")
    args = parser.parse_args(argv)
    if args.log.exists():
        parser.error(f"refusing to overwrite existing log: {args.log}")
    try:
        run(args)
    except (OSError, ValueError, subprocess.SubprocessError, gzip.BadGzipFile) as error:
        print(f"FastVEP annotation error: {error}", file=sys.stderr)
        return 2
    print(f"Annotated VCF: {args.output}")
    print(f"Run manifest: {args.output.with_name(args.output.name + '.run_manifest.json')}")
    print("This annotated the supplied VCF; it did not discover variants from RNA-seq reads.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
