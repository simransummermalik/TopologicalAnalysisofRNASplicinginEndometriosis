#!/usr/bin/env python3
"""Remove a paired read if either mate aligns to a PhiX Bowtie2 index.

Each mate is screened independently against the PhiX index. The original
paired FASTQ files are then streamed together and a pair is retained only if
neither mate ID appeared in its corresponding mapped-read file. This keeps R1
and R2 synchronized and avoids treating an unmapped mate as proof that the
whole pair is PhiX-free.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import sqlite3
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import TextIO


def index_files(prefix: Path) -> list[Path]:
    small = [
        prefix.with_name(prefix.name + f".{part}.bt2")
        for part in ("1", "2", "3", "4", "rev.1", "rev.2")
    ]
    large = [
        prefix.with_name(prefix.name + f".{part}.bt2l")
        for part in ("1", "2", "3", "4", "rev.1", "rev.2")
    ]
    if all(path.is_file() for path in small):
        return small
    if all(path.is_file() for path in large):
        return large
    raise ValueError(
        f"Bowtie2 index is incomplete for prefix {prefix}; expected all six .bt2 or .bt2l files"
    )


def open_fastq(path: Path) -> TextIO:
    if path.name.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def read_record(handle: TextIO, path: Path, record_number: int) -> tuple[str, ...] | None:
    lines = [handle.readline() for _ in range(4)]
    if lines[0] == "":
        if any(lines[1:]):
            raise ValueError(f"{path}: truncated FASTQ near record {record_number}")
        return None
    if any(line == "" for line in lines):
        raise ValueError(f"{path}: truncated FASTQ at record {record_number}")
    header, sequence, plus, quality = lines
    if not header.startswith("@") or not plus.startswith("+"):
        raise ValueError(f"{path}: invalid FASTQ structure at record {record_number}")
    if len(sequence.rstrip("\r\n")) != len(quality.rstrip("\r\n")):
        raise ValueError(f"{path}: sequence/quality length mismatch at record {record_number}")
    return tuple(lines)


def read_id(record: tuple[str, ...], path: Path, record_number: int) -> str:
    token = record[0][1:].strip().split()
    if not token:
        raise ValueError(f"{path}: empty read name at record {record_number}")
    # Bowtie2's single-end SAM/read outputs use the first FASTQ header token;
    # remove the conventional mate suffix so both original mates share a key.
    return re.sub(r"/[12]$", "", token[0])


def mapped_fastq_ids(path: Path, database: sqlite3.Connection, mate: str) -> int:
    if not path.is_file():
        return 0
    inserted = 0
    with open_fastq(path) as handle:
        record_number = 0
        while True:
            record_number += 1
            record = read_record(handle, path, record_number)
            if record is None:
                break
            name = read_id(record, path, record_number)
            database.execute("INSERT OR IGNORE INTO mapped_reads (read_id, mate) VALUES (?, ?)", (name, mate))
            inserted += 1
    return inserted


def screen_command(index: str, reads: Path, aligned: Path, threads: int) -> list[str]:
    return [
        "bowtie2",
        "-x",
        index,
        "-U",
        str(reads.resolve()),
        "--very-sensitive-local",
        "--no-unal",
        "--al-gz",
        str(aligned),
        "-S",
        "/dev/null",
        "-p",
        str(threads),
    ]


def run(args: argparse.Namespace) -> dict:
    for path in (args.read1, args.read2):
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"missing or empty input FASTQ: {path}")
    if args.read1.resolve() == args.read2.resolve():
        raise ValueError("read1 and read2 must be different files")
    if args.threads < 1:
        raise ValueError("threads must be positive")
    if args.summary.exists() or args.output1.exists() or args.output2.exists():
        raise ValueError("refusing to overwrite a filtered FASTQ or summary")
    if args.workdir.exists():
        raise ValueError(f"temporary work folder already exists: {args.workdir}")
    prefix = Path(args.index)
    indexes = index_files(prefix)
    args.output1.parent.mkdir(parents=True, exist_ok=True)
    args.output2.parent.mkdir(parents=True, exist_ok=True)
    args.summary.parent.mkdir(parents=True, exist_ok=True)
    args.workdir.mkdir(parents=True)

    aligned1 = args.workdir / "phix_aligned.R1.fastq.gz"
    aligned2 = args.workdir / "phix_aligned.R2.fastq.gz"
    partial1 = args.output1.with_name(args.output1.name + ".partial")
    partial2 = args.output2.with_name(args.output2.name + ".partial")
    if partial1.exists() or partial2.exists():
        raise ValueError("partial filtered FASTQ output already exists; inspect before retrying")
    commands = [
        screen_command(args.index, args.read1, aligned1, args.threads),
        screen_command(args.index, args.read2, aligned2, args.threads),
    ]
    logs = [args.workdir / "bowtie2.R1.log", args.workdir / "bowtie2.R2.log"]
    connection = None
    try:
        for command, log in zip(commands, logs):
            with log.open("w", encoding="utf-8") as handle:
                subprocess.run(command, stdout=subprocess.DEVNULL, stderr=handle, check=True)

        database_path = args.workdir / "mapped_read_ids.sqlite"
        connection = sqlite3.connect(database_path)
        connection.execute(
            "CREATE TABLE mapped_reads (read_id TEXT NOT NULL, mate TEXT NOT NULL, PRIMARY KEY(read_id, mate))"
        )
        mapped1_records = mapped_fastq_ids(aligned1, connection, "R1")
        mapped2_records = mapped_fastq_ids(aligned2, connection, "R2")
        connection.commit()

        input_pairs = removed_pairs = r1_hits = r2_hits = 0
        with open_fastq(args.read1) as r1, open_fastq(args.read2) as r2, gzip.open(
            partial1, "wt", encoding="utf-8", newline=""
        ) as out1, gzip.open(partial2, "wt", encoding="utf-8", newline="") as out2:
            while True:
                number = input_pairs + 1
                first = read_record(r1, args.read1, number)
                second = read_record(r2, args.read2, number)
                if first is None and second is None:
                    break
                if first is None or second is None:
                    raise ValueError("R1 and R2 FASTQ files contain different record counts")
                first_id = read_id(first, args.read1, number)
                second_id = read_id(second, args.read2, number)
                if first_id != second_id:
                    raise ValueError(
                        f"FASTQ mates are out of sync at pair {number}: {first_id!r} != {second_id!r}"
                    )
                hit1 = connection.execute(
                    "SELECT 1 FROM mapped_reads WHERE read_id=? AND mate='R1'", (first_id,)
                ).fetchone() is not None
                hit2 = connection.execute(
                    "SELECT 1 FROM mapped_reads WHERE read_id=? AND mate='R2'", (first_id,)
                ).fetchone() is not None
                input_pairs += 1
                r1_hits += int(hit1)
                r2_hits += int(hit2)
                if hit1 or hit2:
                    removed_pairs += 1
                    continue
                out1.writelines(first)
                out2.writelines(second)
        connection.close()
        connection = None
        partial1.rename(args.output1)
        partial2.rename(args.output2)
        summary = {
            "status": "complete",
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "method": "independent Bowtie2 local screens; remove the entire pair if either mate aligns to PhiX",
            "index_prefix": str(prefix.resolve()),
            "index_checksums": {str(path.resolve()): _sha256(path) for path in indexes},
            "input_read1": str(args.read1.resolve()),
            "input_read2": str(args.read2.resolve()),
            "input_pairs": input_pairs,
            "pairs_with_R1_PhiX_alignment": r1_hits,
            "pairs_with_R2_PhiX_alignment": r2_hits,
            "pairs_removed_if_either_mate_hits": removed_pairs,
            "pairs_retained": input_pairs - removed_pairs,
            "mapped_R1_read_records": mapped1_records,
            "mapped_R2_read_records": mapped2_records,
            "output_read1": str(args.output1.resolve()),
            "output_read2": str(args.output2.resolve()),
            "commands": commands,
            "logs": [str(path.resolve()) for path in logs],
            "temporary_alignment_lists_removed": True,
        }
        with args.summary.open("x", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2, sort_keys=True)
            handle.write("\n")
        for path in (
            aligned1,
            aligned2,
            database_path,
            database_path.with_name(database_path.name + "-wal"),
            database_path.with_name(database_path.name + "-shm"),
        ):
            path.unlink(missing_ok=True)
        return summary
    except BaseException:
        for path in (partial1, partial2):
            path.unlink(missing_ok=True)
        raise
    finally:
        if connection is not None:
            connection.close()


def _sha256(path: Path) -> str:
    import hashlib

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--read1", type=Path, required=True)
    parser.add_argument("--read2", type=Path, required=True)
    parser.add_argument("--index", required=True, help="Bowtie2 PhiX index prefix")
    parser.add_argument("--output1", type=Path, required=True)
    parser.add_argument("--output2", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    parser.add_argument("--workdir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args(argv)
    try:
        summary = run(args)
    except (OSError, ValueError, sqlite3.Error, subprocess.SubprocessError) as error:
        print(f"PhiX screen error: {error}", file=sys.stderr)
        return 2
    print(
        f"PhiX screen complete: removed {summary['pairs_removed_if_either_mate_hits']:,} of "
        f"{summary['input_pairs']:,} read pairs; retained {summary['pairs_retained']:,}."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
