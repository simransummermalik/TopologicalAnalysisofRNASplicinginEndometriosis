#!/usr/bin/env python3
"""Attach exact annotated exon-boundary gene candidates to junction review rows.

This is a coordinate triage step. It does not call a junction novel, assemble a
transcript, or prove that a candidate is biological.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import TextIO

ATTRIBUTE_RE = re.compile(r'([\w.]+) "([^"]*)"')
STRANDS = {"1": "+", "2": "-"}


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def exon_boundary_maps(gtf: Path):
    """Map transcript-oriented exon donor/acceptor coordinates to gene IDs."""
    donors: dict[tuple[str, str, int], set[str]] = defaultdict(set)
    acceptors: dict[tuple[str, str, int], set[str]] = defaultdict(set)
    with open_text(gtf) as handle:
        for line_number, raw in enumerate(handle, start=1):
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{gtf}:{line_number}: expected 9 GTF columns")
            if fields[2] != "exon" or fields[6] not in {"+", "-"}:
                continue
            attributes = dict(ATTRIBUTE_RE.findall(fields[8]))
            gene_id = attributes.get("gene_id")
            if not gene_id:
                raise ValueError(f"{gtf}:{line_number}: exon has no gene_id")
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as error:
                raise ValueError(f"{gtf}:{line_number}: invalid exon coordinates") from error
            if start < 1 or end < start:
                raise ValueError(f"{gtf}:{line_number}: invalid exon interval")

            strand = fields[6]
            donor = end if strand == "+" else start
            acceptor = start if strand == "+" else end
            donors[(fields[0], strand, donor)].add(gene_id)
            acceptors[(fields[0], strand, acceptor)].add(gene_id)
    return donors, acceptors


def classify(donor_genes: set[str], acceptor_genes: set[str]) -> tuple[set[str], str]:
    shared = donor_genes & acceptor_genes
    if len(shared) == 1:
        status = "unique_gene_boundary_match"
    elif len(shared) > 1:
        status = "ambiguous_gene_boundary_match"
    elif donor_genes and acceptor_genes:
        status = "boundaries_match_different_genes"
    else:
        status = "one_or_both_boundaries_not_annotated"
    return shared, status


def annotate(candidates: Path, gtf: Path, output: Path) -> dict[str, int]:
    if output.exists():
        raise ValueError(f"refusing to overwrite existing output: {output}")
    donors, acceptors = exon_boundary_maps(gtf)
    required = {
        "sample_id",
        "chromosome",
        "intron_start",
        "intron_end",
        "strand",
        "supporting_read_alignments",
        "map_status",
        "candidate_gene_ids",
    }
    counts: dict[str, int] = defaultdict(int)
    output.parent.mkdir(parents=True, exist_ok=True)
    with candidates.open(newline="", encoding="utf-8") as source:
        reader = csv.DictReader(source, delimiter="\t")
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{candidates}: expected the junction_candidates.tsv columns"
            )
        extra = [
            "donor_boundary",
            "acceptor_boundary",
            "donor_gene_ids",
            "acceptor_gene_ids",
            "boundary_gene_ids",
            "boundary_assignment",
        ]
        with output.open("x", newline="", encoding="utf-8") as destination:
            writer = csv.DictWriter(
                destination,
                fieldnames=[*reader.fieldnames, *extra],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            for line_number, row in enumerate(reader, start=2):
                strand = STRANDS.get(row["strand"])
                if strand is None:
                    raise ValueError(
                        f"{candidates}:{line_number}: strand must be 1 (+) or 2 (-)"
                    )
                try:
                    start, end = int(row["intron_start"]), int(row["intron_end"])
                except ValueError as error:
                    raise ValueError(
                        f"{candidates}:{line_number}: invalid intron coordinates"
                    ) from error
                if start < 1 or end < start:
                    raise ValueError(
                        f"{candidates}:{line_number}: invalid intron interval"
                    )
                if strand == "+":
                    donor_boundary, acceptor_boundary = start - 1, end + 1
                else:
                    donor_boundary, acceptor_boundary = end + 1, start - 1
                locus = row["chromosome"], strand
                donor_genes = donors.get((*locus, donor_boundary), set())
                acceptor_genes = acceptors.get((*locus, acceptor_boundary), set())
                shared, assignment = classify(donor_genes, acceptor_genes)
                writer.writerow(
                    {
                        **row,
                        "donor_boundary": donor_boundary,
                        "acceptor_boundary": acceptor_boundary,
                        "donor_gene_ids": ";".join(sorted(donor_genes)) or ".",
                        "acceptor_gene_ids": ";".join(sorted(acceptor_genes)) or ".",
                        "boundary_gene_ids": ";".join(sorted(shared)) or ".",
                        "boundary_assignment": assignment,
                    }
                )
                counts[assignment] += 1
    return dict(counts)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--gtf", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    for path in (args.candidates, args.gtf):
        if not path.is_file():
            parser.error(f"input file does not exist: {path}")
    try:
        counts = annotate(args.candidates, args.gtf, args.output)
    except (OSError, ValueError, csv.Error) as error:
        print(f"candidate annotation error: {error}", file=sys.stderr)
        return 2
    print(f"Annotated candidate coordinates: {args.output}")
    print("Boundary assignments: " + ", ".join(
        f"{status}={count}" for status, count in sorted(counts.items())
    ))
    print("These are coordinate matches to annotated exon boundaries, not transcript or fusion calls.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
