#!/usr/bin/env python3
"""Draw an annotated gene locus with observed Splice Girl junctions.

This is a review graphic, not a transcript assembler or fusion caller. It reads
the GTF and junction-to-node map used by preprocessing, then places transcript
exons and one sample's graph edges on the same genomic coordinate axis.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import math
import re
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TextIO

NODE_RE = re.compile(r"^(.+):(\d+)-(\d+):([+-])$")
ATTRIBUTE_RE = re.compile(r'([\w.]+)\s+"([^"]*)"')


@dataclass
class Transcript:
    transcript_id: str
    chromosome: str
    strand: str
    exons: set[tuple[int, int]] = field(default_factory=set)
    observed_support: float = 0.0


@dataclass
class Edge:
    source: str
    target: str
    support: float
    chromosome: str
    strand: str
    annotated_introns: set[tuple[int, int]] = field(default_factory=set)
    candidate_only: bool = False

    @property
    def annotated(self) -> bool:
        return bool(self.annotated_introns)


def parse_node(node_id: str, context: str) -> tuple[str, int, int, str]:
    match = NODE_RE.fullmatch(node_id)
    if not match:
        raise ValueError(
            f"{context}: expected a genomic node like chr1:100-200:+; got {node_id!r}"
        )
    chromosome, start_text, end_text, strand = match.groups()
    start, end = int(start_text), int(end_text)
    if start < 1 or end < start:
        raise ValueError(f"{context}: invalid node interval {node_id!r}")
    return chromosome, start, end, strand


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def read_observed_edges(
    path: Path, sample_id: str, gene_id: str, allow_empty: bool = False
) -> dict[tuple[str, str], Edge]:
    required = {"sample_id", "gene_id", "from", "to", "count"}
    edges: dict[tuple[str, str], Edge] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{path}: expected tab-separated columns {', '.join(sorted(required))}"
            )
        for line_number, row in enumerate(reader, start=2):
            if row["sample_id"] != sample_id or row["gene_id"] != gene_id:
                continue
            source, target = row["from"], row["to"]
            try:
                support = float(row["count"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line_number}: count is not numeric") from error
            if not math.isfinite(support) or support <= 0:
                raise ValueError(f"{path}:{line_number}: count must be positive and finite")
            src_chrom, _, _, src_strand = parse_node(source, f"{path}:{line_number}")
            dst_chrom, _, _, dst_strand = parse_node(target, f"{path}:{line_number}")
            if (src_chrom, src_strand) != (dst_chrom, dst_strand):
                raise ValueError(
                    f"{path}:{line_number}: edge endpoints disagree on chromosome/strand"
                )
            key = (source, target)
            if key in edges:
                edges[key].support += support
            else:
                edges[key] = Edge(source, target, support, src_chrom, src_strand)
    if not edges and not allow_empty:
        raise ValueError(
            f"no junction rows found for sample {sample_id!r} and gene {gene_id!r} in {path}"
        )
    loci = {(edge.chromosome, edge.strand) for edge in edges.values()}
    if len(loci) != 1:
        raise ValueError("selected gene's observed edges span multiple chromosomes/strands")
    return edges


def read_gene_map(
    path: Path, gene_id: str
) -> tuple[set[tuple[str, str]], dict[tuple[str, str, str, str], set[tuple[int, int]]]]:
    """Stream the map, retaining only one gene to keep memory use bounded."""
    annotated_edges: set[tuple[str, str]] = set()
    intron_by_edge: dict[
        tuple[str, str, str, str], set[tuple[int, int]]
    ] = defaultdict(set)
    required = {
        "chromosome",
        "intron_start",
        "intron_end",
        "strand",
        "gene_id",
        "from_node",
        "to_node",
    }
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{path}: expected a junction map from build_junction_gene_map.py"
            )
        for line_number, row in enumerate(reader, start=2):
            if row["gene_id"] != gene_id:
                continue
            try:
                start, end = int(row["intron_start"]), int(row["intron_end"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line_number}: invalid intron coordinates") from error
            if start < 1 or end < start or row["strand"] not in {"1", "2"}:
                raise ValueError(f"{path}:{line_number}: invalid map coordinates/strand")
            source, target = row["from_node"], row["to_node"]
            chromosome, _, _, strand = parse_node(source, f"{path}:{line_number}")
            target_chromosome, _, _, target_strand = parse_node(
                target, f"{path}:{line_number}"
            )
            if (
                chromosome != row["chromosome"]
                or target_chromosome != chromosome
                or target_strand != strand
                or row["strand"] != ("1" if strand == "+" else "2")
            ):
                raise ValueError(f"{path}:{line_number}: map node and locus fields disagree")
            edge_key = (source, target)
            annotated_edges.add(edge_key)
            intron_by_edge[(*edge_key, chromosome, strand)].add((start, end))
    return annotated_edges, intron_by_edge


def parse_attributes(value: str) -> dict[str, str]:
    return dict(ATTRIBUTE_RE.findall(value))


def read_gene_transcripts(path: Path, gene_id: str) -> tuple[list[Transcript], str]:
    """Read the selected gene's exons while streaming the full GTF."""
    transcript_exons: dict[str, Transcript] = {}
    gene_names: set[str] = set()
    needle = f'gene_id "{gene_id}"'
    with open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            if not raw_line or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"{path}:{line_number}: expected 9 GTF columns")
            if fields[2] != "exon" or needle not in fields[8]:
                continue
            attributes = parse_attributes(fields[8])
            # Exact attribute comparison avoids accepting a prefix/version neighbor.
            if attributes.get("gene_id") != gene_id:
                continue
            transcript_id = attributes.get("transcript_id")
            if not transcript_id:
                raise ValueError(f"{path}:{line_number}: exon lacks transcript_id")
            chromosome, strand = fields[0], fields[6]
            if strand not in {"+", "-"}:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as error:
                raise ValueError(f"{path}:{line_number}: invalid exon coordinates") from error
            if start < 1 or end < start:
                raise ValueError(f"{path}:{line_number}: invalid exon interval")
            transcript = transcript_exons.setdefault(
                transcript_id, Transcript(transcript_id, chromosome, strand)
            )
            if (transcript.chromosome, transcript.strand) != (chromosome, strand):
                raise ValueError(
                    f"{path}:{line_number}: transcript {transcript_id} spans multiple loci"
                )
            transcript.exons.add((start, end))
            if attributes.get("gene_name"):
                gene_names.add(attributes["gene_name"])
    if not transcript_exons:
        raise ValueError(f"gene {gene_id!r} has no exons in {path}")
    if len(gene_names) > 1:
        raise ValueError(f"gene {gene_id!r} has multiple gene_name values in {path}")
    return list(transcript_exons.values()), next(iter(gene_names), gene_id)


def read_candidate_edges(
    path: Path,
    sample_id: str,
    gene_id: str,
    transcripts: list[Transcript],
    minimum_support: float,
) -> dict[tuple[str, str], Edge]:
    """Project uniquely boundary-matched, unassigned junctions onto exon tracks."""
    required = {
        "sample_id",
        "chromosome",
        "intron_start",
        "intron_end",
        "strand",
        "supporting_read_alignments",
        "map_status",
        "boundary_gene_ids",
        "boundary_assignment",
    }
    transcript = transcripts[0]
    source_exons: dict[int, set[tuple[int, int]]] = defaultdict(set)
    target_exons: dict[int, set[tuple[int, int]]] = defaultdict(set)
    for item in transcripts:
        for start, end in item.exons:
            donor = end if item.strand == "+" else start
            acceptor = start if item.strand == "+" else end
            source_exons[donor].add((start, end))
            target_exons[acceptor].add((start, end))

    edges: dict[tuple[str, str], Edge] = {}
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(
                f"{path}: expected output from annotate_junction_candidates.py"
            )
        for line_number, row in enumerate(reader, start=2):
            if row["sample_id"] != sample_id or row["map_status"] != "not_in_graph_map":
                continue
            if row["boundary_assignment"] != "unique_gene_boundary_match":
                continue
            if gene_id not in row["boundary_gene_ids"].split(";"):
                continue
            try:
                support = float(row["supporting_read_alignments"])
                start, end = int(row["intron_start"]), int(row["intron_end"])
            except (TypeError, ValueError) as error:
                raise ValueError(f"{path}:{line_number}: invalid candidate values") from error
            if not math.isfinite(support) or support < minimum_support:
                continue
            expected_strand = "1" if transcript.strand == "+" else "2"
            if row["chromosome"] != transcript.chromosome or row["strand"] != expected_strand:
                raise ValueError(
                    f"{path}:{line_number}: candidate and GTF disagree on chromosome/strand"
                )
            donor, acceptor = (
                (start - 1, end + 1)
                if transcript.strand == "+"
                else (end + 1, start - 1)
            )
            left = source_exons.get(donor, set())
            right = target_exons.get(acceptor, set())
            if not left or not right:
                continue
            # Exons sharing a splice boundary form one display node here. These
            # candidate-only intervals are not added to the Hodge graph input.
            source_start = min(exon[0] for exon in left)
            source_end = max(exon[1] for exon in left)
            target_start = min(exon[0] for exon in right)
            target_end = max(exon[1] for exon in right)
            source = (
                f"{transcript.chromosome}:{source_start}-{source_end}:{transcript.strand}"
            )
            target = (
                f"{transcript.chromosome}:{target_start}-{target_end}:{transcript.strand}"
            )
            if source == target:
                continue
            key = source, target
            if key in edges:
                edges[key].support += support
            else:
                edges[key] = Edge(
                    source,
                    target,
                    support,
                    transcript.chromosome,
                    transcript.strand,
                )
    return edges


def transcript_edge_pairs(
    transcript: Transcript,
    edges_by_intron: dict[tuple[str, str, int, int], set[tuple[str, str]]],
) -> set[tuple[str, str]]:
    """Return graph edges represented by adjacent exons in this transcript."""
    exons = sorted(transcript.exons)
    if transcript.strand == "-":
        exons.reverse()
    pairs: set[tuple[str, str]] = set()
    for source_exon, target_exon in zip(exons, exons[1:]):
        left, right = sorted((source_exon, target_exon))
        intron_start, intron_end = left[1] + 1, right[0] - 1
        if intron_start > intron_end:
            continue
        pairs.update(
            edges_by_intron.get(
                (transcript.chromosome, transcript.strand, intron_start, intron_end),
                set(),
            )
        )
    return pairs


def attach_annotation(
    edges: dict[tuple[str, str], Edge],
    annotated_edges: set[tuple[str, str]],
    intron_by_edge: dict[tuple[str, str, str, str], set[tuple[int, int]]],
    chromosome: str,
    strand: str,
) -> None:
    for key, edge in edges.items():
        if key in annotated_edges:
            edge.annotated_introns = set(
                intron_by_edge.get((*key, chromosome, strand), set())
            )


def svg_text(x: float, y: float, text: str, *, class_name: str = "", anchor: str = "start") -> str:
    cls = f' class="{class_name}"' if class_name else ""
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}"{cls}>'
        f"{html.escape(text)}</text>"
    )


def coordinate_label(value: int) -> str:
    return f"{value:,}"


def draw_svg(
    output: Path,
    sample_id: str,
    gene_id: str,
    gene_name: str,
    chromosome: str,
    strand: str,
    transcripts: list[Transcript],
    edges: list[Edge],
    all_edge_count: int,
    transcript_limit: int,
    edge_limit: int,
    edges_by_intron: dict[tuple[str, str, int, int], set[tuple[str, str]]],
) -> None:
    width = 1500
    left, right = 300.0, 80.0
    plot_width = width - left - right
    exon_coordinates = [coordinate for transcript in transcripts for exon in transcript.exons for coordinate in exon]
    node_coordinates = [
        coordinate
        for edge in edges
        for node_id in (edge.source, edge.target)
        for coordinate in parse_node(node_id, "junction table")[1:3]
    ]
    low, high = min(exon_coordinates + node_coordinates), max(exon_coordinates + node_coordinates)
    padding = max(100, int((high - low) * 0.025))
    low, high = max(1, low - padding), high + padding
    span = max(1, high - low)

    def xpos(position: int) -> float:
        return left + (position - low) / span * plot_width

    # Rank transcripts by the observed edges they can explain, then by length.
    for transcript in transcripts:
        transcript_edges = transcript_edge_pairs(transcript, edges_by_intron)
        transcript.observed_support = sum(
            edge.support for edge in edges if (edge.source, edge.target) in transcript_edges
        )
    shown_transcripts = sorted(
        transcripts,
        key=lambda item: (
            item.observed_support,
            len(item.exons),
            sum(end - start + 1 for start, end in item.exons),
            item.transcript_id,
        ),
        reverse=True,
    )[:transcript_limit]

    # Greedy interval partitioning keeps overlapping arcs on separate levels.
    arc_records = []
    for edge in edges:
        _, src_start, src_end, edge_strand = parse_node(edge.source, "junction table")
        _, dst_start, dst_end, _ = parse_node(edge.target, "junction table")
        if edge.annotated_introns:
            intron_start, intron_end = sorted(edge.annotated_introns)[0]
            if edge_strand == "+":
                donor, acceptor = intron_start - 1, intron_end + 1
            else:
                donor, acceptor = intron_end + 1, intron_start - 1
        elif edge_strand == "+":
            donor, acceptor = src_end, dst_start
        else:
            donor, acceptor = src_start, dst_end
        arc_records.append((edge, donor, acceptor, xpos(donor), xpos(acceptor)))
    arc_records.sort(key=lambda item: (min(item[3], item[4]), max(item[3], item[4]), -item[0].support))
    levels: list[list[tuple[float, float]]] = []
    assigned = []
    for edge, donor, acceptor, x1, x2 in arc_records:
        lo, hi = sorted((x1, x2))
        for level, occupied in enumerate(levels):
            if all(hi < old_lo - 6 or lo > old_hi + 6 for old_lo, old_hi in occupied):
                occupied.append((lo, hi))
                assigned.append((edge, donor, acceptor, x1, x2, level))
                break
        else:
            levels.append([(lo, hi)])
            assigned.append((edge, donor, acceptor, x1, x2, len(levels) - 1))

    arc_gap = 23.0
    arc_baseline = 285.0 + max(1, len(levels)) * arc_gap
    track_top = arc_baseline + 120
    transcript_gap = 44.0
    axis_y = track_top + len(shown_transcripts) * transcript_gap + 48
    table_top = axis_y + 68
    table_row_height = 30
    visible_table_rows = min(len(edges), edge_limit)
    height = int(table_top + 62 + (visible_table_rows + 1) * table_row_height + 90)

    palette = {
        "muted": "#756b74",
        "line": "#d9d3d8",
        "exon": "#7a3d60",
        "exon-light": "#ecdce5",
        "known": "#a72e73",
        "candidate": "#b26b16",
        "white": "#ffffff",
    }
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
        '<title id="title">Splice Girl gene locus view</title>',
        '<desc id="desc">Annotated transcript exons from the supplied GTF and observed splice junction graph edges for one gene and one sample.</desc>',
        '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#342b33}.title{font-size:26px;font-weight:700}.subtitle{font-size:16px}.section{font-size:18px;font-weight:700}.small{font-size:13px;fill:#756b74}.tiny{font-size:12px}.tablehead{font-size:12px;font-weight:700;fill:#756b74;letter-spacing:.04em}.tabletext{font-size:12px}.exonlabel{font-size:11px;font-weight:700;fill:#fff}.transcript{font-size:12px}.axis{font-size:11px;fill:#756b74}</style>',
        '<defs><marker id="arrow-known" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L8,4 L0,8 z" fill="#a72e73"/></marker><marker id="arrow-candidate" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto" markerUnits="strokeWidth"><path d="M0,0 L8,4 L0,8 z" fill="#b26b16"/></marker></defs>',
        f'<rect width="100%" height="100%" fill="{palette["white"]}"/>',
        svg_text(40, 45, "SPLICE GIRL  /  GENE LOCUS", class_name="title"),
        svg_text(40, 76, f"{gene_name}  ·  {gene_id}", class_name="subtitle"),
        svg_text(40, 101, f"Sample {sample_id}  ·  {chromosome}:{coordinate_label(low)}–{coordinate_label(high)}  ·  strand {strand}", class_name="small"),
        svg_text(40, 130, "Coordinates follow the supplied GTF (1-based, closed); the axis increases left to right.", class_name="small"),
        svg_text(40, 171, "OBSERVED SPLICE CONNECTIONS", class_name="section"),
        svg_text(40, 194, "Arrow width reflects supporting read alignments.", class_name="small"),
        svg_text(40, 215, "Candidate-only arcs are coordinate matches for review; they are not included in the Hodge input.", class_name="small"),
        f'<line x1="40" y1="237" x2="58" y2="237" stroke="{palette["known"]}" stroke-width="4"/>',
        svg_text(66, 241, "edge in supplied GTF map", class_name="small"),
        f'<line x1="280" y1="237" x2="298" y2="237" stroke="{palette["candidate"]}" stroke-width="4"/>',
        svg_text(306, 241, "not in map — review source", class_name="small"),
        f'<line x1="{left:.1f}" y1="{arc_baseline:.1f}" x2="{width-right:.1f}" y2="{arc_baseline:.1f}" stroke="{palette["line"]}" stroke-width="1.5"/>',
    ]

    max_support = max(edge.support for edge in edges)
    for edge, donor, acceptor, x1, x2, level in assigned:
        lift = (level + 1) * arc_gap + 12
        control_y = arc_baseline - lift
        color = palette["known"] if edge.annotated else palette["candidate"]
        marker = "arrow-known" if edge.annotated else "arrow-candidate"
        stroke_width = 1.5 + 4.5 * math.sqrt(edge.support / max_support)
        if abs(x2 - x1) < 1:
            path_d = f"M{x1:.1f},{arc_baseline:.1f} C{x1+35:.1f},{control_y:.1f} {x1-35:.1f},{control_y:.1f} {x2:.1f},{arc_baseline:.1f}"
        else:
            path_d = f"M{x1:.1f},{arc_baseline:.1f} Q{(x1+x2)/2:.1f},{control_y:.1f} {x2:.1f},{arc_baseline:.1f}"
        status = "in supplied annotation map" if edge.annotated else "not found in supplied map; review before interpretation"
        introns = ", ".join(
            f"{chromosome}:{coordinate_label(start)}-{coordinate_label(end)}"
            for start, end in sorted(edge.annotated_introns)
        )
        tooltip = (
            f"{edge.support:g} supporting read alignments; {status}. "
            f"{len(edge.annotated_introns)} annotated intron interval(s): {introns or 'none'}; "
            f"from {edge.source} to {edge.target}."
        )
        parts.append(
            f'<path d="{path_d}" fill="none" stroke="{color}" stroke-width="{stroke_width:.2f}" marker-end="url(#{marker})"><title>{html.escape(tooltip)}</title></path>'
        )
        label_y = control_y + 16
        parts.append(svg_text((x1 + x2) / 2, label_y, f"{edge.support:g}", class_name="tiny", anchor="middle"))

    # Draw one block per distinct graph node used by the visible edges.
    node_ids = sorted(
        {node_id for edge in edges for node_id in (edge.source, edge.target)},
        key=lambda node_id: parse_node(node_id, "junction table")[1],
    )
    node_names = {node_id: f"N{index}" for index, node_id in enumerate(node_ids, 1)}
    for node_id in node_ids:
        _, node_start, node_end, _ = parse_node(node_id, "junction table")
        x, w = xpos(node_start), max(3.0, xpos(node_end) - xpos(node_start))
        parts.append(
            f'<rect x="{x:.1f}" y="{arc_baseline-12:.1f}" width="{w:.1f}" height="24" rx="3" fill="{palette["exon-light"]}" stroke="{palette["exon"]}" stroke-width="1.5"><title>{html.escape(node_id)}</title></rect>'
        )
        if w > 26:
            parts.append(svg_text(x + w / 2, arc_baseline + 4, node_names[node_id], class_name="exonlabel", anchor="middle"))

    parts.extend(
        [
            svg_text(40, track_top - 26, "ANNOTATED TRANSCRIPTS", class_name="section"),
            svg_text(40, track_top - 5, "Exon labels follow each transcript's 5′→3′ order.", class_name="small"),
        ]
    )
    for row_index, transcript in enumerate(shown_transcripts):
        y = track_top + row_index * transcript_gap
        transcript_label = transcript.transcript_id
        if len(transcript_label) > 31:
            transcript_label = transcript_label[:28] + "…"
        support_text = " · observed" if transcript.observed_support > 0 else " · annotation"
        parts.append(svg_text(left - 12, y + 4, transcript_label + support_text, class_name="transcript", anchor="end"))
        exons = sorted(transcript.exons, reverse=(transcript.strand == "-"))
        for exon_number, (start, end) in enumerate(exons, start=1):
            x, exon_width = xpos(start), max(3.0, xpos(end) - xpos(start))
            title = (
                f"{gene_name}, transcript {transcript.transcript_id}, exon {exon_number}: "
                f"{chromosome}:{coordinate_label(start)}-{coordinate_label(end)} ({strand})"
            )
            parts.append(
                f'<rect x="{x:.1f}" y="{y-10:.1f}" width="{exon_width:.1f}" height="20" rx="2" fill="{palette["exon"]}" stroke="#5c2845" stroke-width="1"><title>{html.escape(title)}</title></rect>'
            )
            if exon_width > 24:
                parts.append(svg_text(x + exon_width / 2, y + 4, f"E{exon_number}", class_name="exonlabel", anchor="middle"))

    parts.extend(
        [
            f'<line x1="{left:.1f}" y1="{axis_y:.1f}" x2="{width-right:.1f}" y2="{axis_y:.1f}" stroke="{palette["muted"]}" stroke-width="1"/>',
        ]
    )
    for fraction in (0, 0.25, 0.5, 0.75, 1):
        x = left + fraction * plot_width
        coordinate = round(low + fraction * span)
        parts.append(f'<line x1="{x:.1f}" y1="{axis_y:.1f}" x2="{x:.1f}" y2="{axis_y+6:.1f}" stroke="{palette["muted"]}"/>')
        parts.append(svg_text(x, axis_y + 22, coordinate_label(coordinate), class_name="axis", anchor="middle"))

    parts.extend(
        [
            svg_text(40, table_top, "JUNCTION DETAILS", class_name="section"),
            svg_text(40, table_top + 22, "Status checks the exact graph edge against the supplied GENCODE-derived map.", class_name="small"),
        ]
    )
    columns = [40, 86, 510, 955, 1100]
    header_y = table_top + 53
    for x, label in zip(columns, ("EDGE", "FROM → TO", "READ SUPPORT", "STATUS", "ANNOTATED INTRON")):
        parts.append(svg_text(x, header_y, label, class_name="tablehead"))
    row_edges = sorted(edges, key=lambda edge: (-edge.support, edge.source, edge.target))[:edge_limit]
    for index, edge in enumerate(row_edges):
        y = header_y + (index + 1) * table_row_height
        fill = "#f8f5f7" if index % 2 == 0 else "#ffffff"
        parts.append(f'<rect x="36" y="{y-19}" width="1428" height="25" fill="{fill}"/>')
        status = (
            "candidate only; not in Hodge"
            if edge.candidate_only
            else "annotated" if edge.annotated else "not in map — review"
        )
        color = palette["known"] if edge.annotated else palette["candidate"]
        intron = "—"
        if edge.annotated_introns:
            first_start, first_end = sorted(edge.annotated_introns)[0]
            intron = f"{coordinate_label(first_start)}–{coordinate_label(first_end)}"
            if len(edge.annotated_introns) > 1:
                intron += f" (+{len(edge.annotated_introns)-1})"
        source = edge.source
        target = edge.target
        source_label = f"{node_names[source]} ({source})"
        target_label = f"{node_names[target]} ({target})"
        label = f"{source_label} → {target_label}"
        if len(label) > 63:
            label = f"{node_names[source]} → {node_names[target]}  (hover arc for full node coordinates)"
        for x, text in zip(
            columns,
            (f"J{index+1}", label, f"{edge.support:g}", status, intron),
        ):
            parts.append(svg_text(x, y, text, class_name="tabletext"))
        # Status color uses a small rule at row start for quick scanning.
        parts.append(f'<rect x="36" y="{y-19}" width="3" height="25" fill="{color}"/>')

    note_y = header_y + (visible_table_rows + 1) * table_row_height + 35
    parts.append(svg_text(40, note_y, "Interpretation: a junction is a local connection supported by reads; it does not prove a full-length new transcript.", class_name="small"))
    parts.append(svg_text(40, note_y + 21, "This input contains within-gene junctions. It cannot detect or confirm a gene fusion; use a separately validated fusion caller.", class_name="small"))
    parts.append(svg_text(40, note_y + 42, "Candidate arcs are separate evidence and are not part of the analyzed Hodge graph.", class_name="small"))
    if len(transcripts) > transcript_limit:
        parts.append(svg_text(width - 40, track_top - 5, f"Showing {transcript_limit} of {len(transcripts)} annotated transcripts", class_name="small", anchor="end"))
    if all_edge_count > len(edges):
        parts.append(svg_text(width - 40, table_top + 22, f"Showing top {len(edges)} of {all_edge_count} edges by read support", class_name="small", anchor="end"))
    parts.append("</svg>")
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("x", encoding="utf-8") as handle:
        handle.write("\n".join(parts) + "\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Draw annotated transcript exons and one sample's observed splice junctions on a genomic coordinate axis."
    )
    parser.add_argument("--junctions", required=True, type=Path, help="Splice Girl junction TSV")
    parser.add_argument("--gene-map", required=True, type=Path, help="matching GENCODE-derived junction map")
    parser.add_argument("--gtf", required=True, type=Path, help="matching plain or .gz GENCODE GTF")
    parser.add_argument("--sample", required=True, help="sample_id in the junction TSV")
    parser.add_argument("--gene", required=True, help="versioned gene_id in the junction TSV and GTF")
    parser.add_argument(
        "--annotated-candidates",
        type=Path,
        help=(
            "optional output from annotate_junction_candidates.py; uniquely "
            "gene-boundary-matched candidates are overlaid in amber"
        ),
    )
    parser.add_argument("--output", required=True, type=Path, help="new SVG output path; existing files are never overwritten")
    parser.add_argument("--max-transcripts", type=int, default=8, help="maximum transcript tracks to draw (default: 8)")
    parser.add_argument("--max-edges", type=int, default=24, help="maximum junction arcs/table rows to draw (default: 24)")
    parser.add_argument("--min-count", type=float, default=1, help="minimum read support to display (default: 1)")
    args = parser.parse_args()
    for path in (args.junctions, args.gene_map, args.gtf):
        if not path.is_file():
            parser.error(f"input file does not exist: {path}")
    if args.annotated_candidates is not None and not args.annotated_candidates.is_file():
        parser.error(f"input file does not exist: {args.annotated_candidates}")
    if args.max_transcripts < 1 or args.max_edges < 1:
        parser.error("--max-transcripts and --max-edges must be positive")
    if not math.isfinite(args.min_count) or args.min_count < 0:
        parser.error("--min-count must be finite and nonnegative")
    return args


def main() -> int:
    args = parse_args()
    try:
        edges_by_key = read_observed_edges(
            args.junctions,
            args.sample,
            args.gene,
            allow_empty=args.annotated_candidates is not None,
        )
        edges_by_key = {
            key: edge for key, edge in edges_by_key.items() if edge.support >= args.min_count
        }
        if not edges_by_key and args.annotated_candidates is None:
            raise ValueError("no selected junction edges remain after applying --min-count")
        annotated_edges, intron_by_edge = read_gene_map(args.gene_map, args.gene)
        transcripts, gene_name = read_gene_transcripts(args.gtf, args.gene)
        chromosomes = {transcript.chromosome for transcript in transcripts}
        strands = {transcript.strand for transcript in transcripts}
        if len(chromosomes) != 1 or len(strands) != 1:
            raise ValueError("selected gene's GTF transcripts span multiple chromosomes/strands")
        chromosome, strand = next(iter(chromosomes)), next(iter(strands))
        observed_loci = {
            (item.chromosome, item.strand) for item in edges_by_key.values()
        }
        if observed_loci and observed_loci != {(chromosome, strand)}:
            raise ValueError(
                "junction table and GTF disagree on chromosome or strand; confirm matching genome build and gene ID"
            )
        attach_annotation(
            edges_by_key,
            annotated_edges,
            intron_by_edge,
            chromosome,
            strand,
        )
        candidate_edges = {}
        if args.annotated_candidates is not None:
            candidate_edges = read_candidate_edges(
                args.annotated_candidates,
                args.sample,
                args.gene,
                transcripts,
                args.min_count,
            )
            for candidate in candidate_edges.values():
                candidate.candidate_only = True
        # Keep review-only support separate from the data used by Hodge. Even
        # when an arc lands on the same displayed exon pair as a known edge,
        # do not merge their counts or relabel the Hodge edge as a candidate.
        display_edges = [*edges_by_key.values(), *candidate_edges.values()]
        if not display_edges:
            raise ValueError(
                "no displayed junctions remain; check sample, gene, support threshold, "
                "and whether any candidate has two uniquely matched annotated boundaries"
            )
        sample_edge_count = len(display_edges)
        edges_by_intron: dict[
            tuple[str, str, int, int], set[tuple[str, str]]
        ] = defaultdict(set)
        for (source, target, map_chromosome, map_strand), intervals in intron_by_edge.items():
            for intron_start, intron_end in intervals:
                edges_by_intron[
                    (map_chromosome, map_strand, intron_start, intron_end)
                ].add((source, target))
        displayed_edges = sorted(
            display_edges,
            key=lambda item: (-item.support, item.source, item.target),
        )[: args.max_edges]
        draw_svg(
            args.output,
            args.sample,
            args.gene,
            gene_name,
            chromosome,
            strand,
            transcripts,
            displayed_edges,
            sample_edge_count,
            args.max_transcripts,
            args.max_edges,
            edges_by_intron,
        )
    except (OSError, ValueError, csv.Error) as error:
        print(f"locus view error: {error}", file=sys.stderr)
        return 2
    print(
        f"Saved {args.output}: {gene_name} ({args.gene}), sample {args.sample}, "
        f"{sample_edge_count} junction edges ({len(displayed_edges)} drawn), "
        f"{len(transcripts)} annotated transcripts; "
        f"{sum(edge.candidate_only for edge in display_edges)} candidate-only edges."
    )
    print("Open the SVG in a browser. Hover exon boxes and arcs for their coordinates and evidence.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
