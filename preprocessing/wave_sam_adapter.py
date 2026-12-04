#!/usr/bin/env python3
"""Normalize query-grouped Wave SAM records for Splice Girl's junction counter.

Wave 2.3 maps the two FASTQ mates independently, emits no NH tag, and does not
set SAM mate flags. This adapter therefore consumes one SAM stream at a time,
uses the stream identity for read1/read2, and marks a primary record eligible
only when Wave emitted no secondary record for that query and its MAPQ meets
the chosen threshold. This is a Wave-specific reported-candidate policy, not
proof of exhaustive uniqueness and not equivalent to HISAT2's NH:i:1.
"""

from __future__ import annotations

from collections import Counter
from typing import Iterable, Iterator


def normalized_records(
    lines: Iterable[str], mate: str, min_mapq: int, metrics: Counter
) -> Iterator[str]:
    """Yield data records annotated with Wave uniqueness and mate tags.

    The Wave 2.3 README documents query-grouped SAM output. Grouping is needed
    so a primary can be withheld when a secondary for the same read was
    reported. Headers are skipped because Splice Girl's counter does not need
    them; each mate is aligned to the same prebuilt index.
    """
    if mate not in {"read1", "read2"}:
        raise ValueError("mate must be read1 or read2")
    if min_mapq < 0:
        raise ValueError("minimum MAPQ must be nonnegative")

    group_name = None
    group: list[list[str]] = []
    line_number = 0

    def emit_group(records: list[list[str]]) -> Iterator[str]:
        if not records:
            return
        metrics["query_groups"] += 1
        secondary_count = sum(bool(int(row[1]) & 256) for row in records)
        if secondary_count:
            metrics["query_groups_with_secondary"] += 1
            metrics["reported_secondary_records"] += secondary_count

        primary = [
            row
            for row in records
            if not int(row[1]) & (4 | 256 | 512 | 2048)
        ]
        if len(primary) > 1:
            metrics["query_groups_with_multiple_primary_records"] += 1
        primary_mapq = None
        if len(primary) == 1:
            try:
                primary_mapq = int(primary[0][4])
            except ValueError as error:
                raise ValueError("Wave SAM contains a non-integer MAPQ") from error
            metrics["mapped_primary_records"] += 1
            if primary_mapq < min_mapq:
                metrics["primary_records_below_min_mapq"] += 1

        eligible = (
            len(primary) == 1
            and secondary_count == 0
            and primary_mapq is not None
            and primary_mapq >= min_mapq
        )
        if eligible:
            metrics["primary_records_marked_wave_unique"] += 1

        for row in records:
            tags = row[11:]
            if any(tag.startswith(("ZP:", "ZU:")) for tag in tags):
                raise ValueError("input Wave SAM already contains adapter tag ZP or ZU")
            row.append(f"ZP:Z:{mate}")
            if eligible and row is primary[0]:
                row.append("ZU:i:1")
            yield "\t".join(row) + "\n"

    for line_number, raw in enumerate(lines, 1):
        if not raw.strip() or raw.startswith("@"):
            continue
        fields = raw.rstrip("\r\n").split("\t")
        if len(fields) < 11:
            raise ValueError(f"Wave SAM line {line_number}: expected at least 11 fields")
        if not fields[0]:
            raise ValueError(f"Wave SAM line {line_number}: empty query name")
        try:
            flag = int(fields[1])
        except ValueError as error:
            raise ValueError(f"Wave SAM line {line_number}: invalid FLAG") from error
        if flag < 0:
            raise ValueError(f"Wave SAM line {line_number}: negative FLAG")
        if group_name is not None and fields[0] != group_name:
            yield from emit_group(group)
            group = []
        group_name = fields[0]
        group.append(fields)

    yield from emit_group(group)
