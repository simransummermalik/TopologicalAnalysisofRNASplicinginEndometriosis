# Dr. White's RNA-seq pipeline expansion plan

**Drafted:** 2026-12-08  
**Status:** The first standalone gene-locus SVG command is implemented. The
existing HISAT2 cohort method remains the reproducible baseline until the new
visual and pipeline branches pass the checks below.

## Goal

Build a traceable workflow that starts with paired RNA-seq reads and can report
read quality, cleaned reads, human alignments, gene-level exon counts, splice
junction graphs, and (as separately validated extensions) fusion or variant
evidence. The graph analysis and the extra discovery layers must remain
separate outputs so a fusion, variant, or gene count is never mistaken for a
Hodge result.

## Keep the current analysis reproducible

The eight-sample GSE315857 analysis is already configured around GRCh38.p14,
GENCODE v50, HISAT2, and frozen junction/statistical rules. Do not silently
replace its aligner, reference, annotation, thresholds, or results with Wave or
T2T outputs. First compare a new path on the same reads and reference. A T2T
analysis is a distinct reference comparison: it needs a matching annotation,
contig naming, exon map, splice-site map, and Wave index, and its results cannot
be mixed into the GRCh38 cohort tables.

## Proposed data flow

```text
paired raw FASTQ
  -> RastQC raw-read reports
  -> Cleaver-X fastp trimming/filtering + fastp-compatible JSON
  -> optional pair-aware PhiX screen/removal, if QC supports contamination
  -> RastQC post-cleaning reports
  -> one splice-aware human aligner and a build-matched reference
  -> alignment QC and retained alignments for review
  -> Cleaver-X gene-level exon counts         [expression / depth context]
  -> Splice Girl junction table               [Hodge graph input]
  -> Splice Girl graph, decomposition, checks, and report

separate optional branches from the same documented read/reference set:
  -> fusion caller + fusion evidence report
  -> variant caller -> VCF -> fastVEP consequence annotation
  -> transcript assembly, only if the input technology and question fit
```

PhiX is a sequencing-control contaminant, not human sequence. Do not assume
that fastp, Wave, or Cleaver-X removes it. The optional Wave path now screens
R1 and R2 independently against a Bowtie2 PhiX index, removes the entire pair
if either mate aligns, checks that the original mates are synchronized, and
records removed/retained pair counts. Enable it only if the library metadata
or read-QC supports contamination. This screen still needs a positive-control
and HPC run before the group adopts its thresholds.

## Work phases and completion gates

### Phase 0 — Freeze a comparable pilot setup

- Use one sample with available raw paired reads and its existing HISAT2 run.
- Use the same cleaned read pair, GRCh38.p14 reference, and GENCODE v50
  annotation for the first Wave-versus-HISAT2 comparison.
- Keep Wave output in a new `wave_*` run folder. Never overwrite the existing
  HISAT2 output.
- Record Wave version, Cleaver-X version, RastQC version, reference/annotation
  checksums, command lines, strandedness, and all QC decisions.
- Install Wave 2.3.0 as the separate public `wave-aligner` Cargo package;
  Splice Girl invokes the `wave` executable and does not bundle it. Keep Wave's
  CC-BY-NC-4.0 license and commercial-use restriction visible to users.

**Gate:** `wave_pipeline.py plan` succeeds and every input is build-matched;
then a single-node Wave run completes without HydraMPP.

### Phase 1 — Quality checks and read preparation

1. Run RastQC on raw R1 and R2; save the HTML/ZIP outputs and machine-readable
   summaries.
2. Run Cleaver-X `fastp` on paired reads; retain trimmed FASTQs, JSON report,
   command, and read-pair counts.
3. If justified, screen trimmed pairs against the PhiX reference. The current
   Wave runner removes the whole pair if either mate maps and writes a pair
   count summary.
4. Run RastQC again after trimming and, if PhiX filtering is enabled, after
   filtering; compare read counts and quality summaries across those stages.
5. Confirm that retained R1/R2 records remain synchronized and reconcile the
   filter's input, removed, and retained pair counts.

**Gate:** all reported input/output counts reconcile; both mates are valid FASTQ
with the same number and order of records; contamination removal is supported by
QC and logged. RastQC is a read-QC reporter, while fastp performs trimming and
filtering; these jobs are not interchangeable.

### Phase 2 — Validate Wave alignment and produce both count types

1. Build a Wave `.wav2` index from the exact GRCh38 FASTA used by the GENCODE
   v50 exon map. A HISAT2 `.ht2` index is not a Wave index.
2. Run Wave's ordinary two-pass splice mode on one cleaned sample first.
3. Preserve the alignment during validation. Inspect alignment summary, mapped
   reads, splice junctions, secondary alignments, and strand orientation.
4. From the same alignment, run Cleaver-X exon counts grouped by `gene_id`.
   Save its matrix and `.summary` so unassigned and ambiguous reads are visible.
5. Separately convert splice evidence to the standard Splice Girl junction TSV
   and run `validate`, `analyze`, and the graph/report commands.
6. Compare the Wave and HISAT2 junction tables on the exact same read set.
   Report shared/missed/extra junctions and support differences; do not call
   either aligner correct merely because the tables differ.

Cleaver-X gene feature counts provide expression/depth context; they do not
feed the Hodge graph. In the current Wave adapter, mates are mapped separately
and counted as reads, not paired fragments. That difference must be stated in
any comparison to fragment-counting tools.

**Gate:** the pilot has a complete manifest, QC, alignment, count summaries,
junction table, and graph; a reviewer can reproduce the run and trace every
reported metric to its input.

### Phase 2A — Make the graph interpretable at the gene locus

**Implemented review view:** [`scripts/locus_view.py`](../scripts/locus_view.py)
draws a sample/gene SVG from the junction TSV, matching GENCODE GTF, and
junction map. It can overlay uniquely boundary-matched `not_in_graph_map`
events in amber from the separate `junction_candidates.tsv` after the GTF
coordinate annotation step. These candidate-only arcs never enter the Hodge
input. The separate
[`scripts/summarize_junction_candidates.py`](../scripts/summarize_junction_candidates.py)
reports which events recur across completed sample runs. Its group summaries
are descriptive, treat missing candidate rows as not reported rather than
biological zeroes, and do not calculate p-values. Usage is in the
[run guide](running_the_tool.md#draw-a-gene-locus-view). Inspect coordinates
against source rows before presenting or interpreting the figure.

The Rust `visualize` SVG explains the Hodge decomposition and preserves
coordinate-based node IDs, but it still does not draw the gene on a genomic
coordinate track. The new standalone figure is an initial view; integrating
this information into the Rust report remains future work. The final view
should let an audience connect graph edges to where the exons sit in the
genome:

- Show the gene symbol/ID, chromosome, strand, and the coordinate convention.
- Draw annotated exon intervals along the genomic locus and draw observed
  junctions as directed arcs between their splice boundaries. Label arcs with
  read support and identify which sample/group supplied the evidence.
- Label each exon with a short display ID (such as X or Y) and its exact
  chromosome interval. Include the gene symbol/ID and the annotation's
  transcript IDs where available. Keep the coordinate scale and strand
  direction explicit; if a candidate joins two separate loci, use two genomic
  tracks connected by a labeled fusion arc rather than pretending both loci
  are one continuous region.
- Mark whether each edge agrees with an annotated transcript, is an observed
  but unannotated splice connection, or is not classifiable from the current
  annotation. Keep the observed, gradient, and cycle panels aligned so a reader
  can see which evidence contributes to the decomposition.
- Explain that Splice Girl's adopted graph nodes are shared-splice-site exon
  loci, not literal transcript exon numbers. Include the underlying interval in
  a node key so users can locate it on the chromosome.
- Call an unusual edge a **candidate splice connection**, not a proven new
  transcript. Pairwise junction counts do not by themselves show that multiple
  distant junctions occur on one RNA molecule. Confirm a transcript path with
  transcript-level/long-read evidence or an independently validated assembly.
- If a connection joins different genes or chromosomes, label it a possible
  fusion candidate and send it through the separate fusion-caller review; do
  not fold it into the within-gene Hodge graph as if it were an ordinary exon
  skip.

For the audience, show a simple example beside the real locus panel:

```text
Annotated transcript:  chr1  [exon X] ---- [exon A] ---- [exon Y]
Observed reads:         chr1  [exon X] -----------------> [exon Y]
```

If X and Y belong to the same gene, that edge is evidence of a direct splice
connection that skips the intervening exon A. If the connection is absent from
the annotation, call it a **candidate unannotated splice event**. It does not
by itself establish a complete new transcript, because separate junction reads
do not prove that all parts occur on the same RNA molecule. If the two ends
belong to different genes or distant loci, show it as a **possible fusion** and
require the fusion workflow below before interpreting it as a chimeric
transcript.

**Gate:** a reviewer can go from a plotted edge to its chromosome coordinates,
read support, annotation status, and source junction row without treating a
candidate as confirmed biology.

### Phase 3 — Validate known splicing before cohort use

- Test the read-preparation and junction path on a known-truth isoform control
  such as Lexogen SIRV data. SIRV is a technical control, not endometriosis
  evidence.
- Use a separate public endometriosis RNA-seq dataset to assess whether
  candidate splice changes recur, after confirming sample tissue, condition,
  phase, read layout, and reference compatibility.
- Treat GSE153739 as a possible small independent check (4 cases, 3 controls,
  mid-proliferative eutopic endometrium); it is underpowered for a strong
  disease claim.
- Review GSE179640 sample labels carefully before using it. It has been used
  for endometriosis alternative-splicing analysis, but reported sample groups
  include different tissue compartments; do not pool lesions and eutopic
  endometrium as if they were one condition.

**Gate:** report which known events are recovered, which are missed, and how
results depend on alignment mode, coverage, and read filtering. Only then decide
whether Wave should become a supported alternative workflow.

### Phase 4 — Add HydraMPP only if cluster scaling is needed

- First establish a correct single-node Wave result.
- Then benchmark the same sample with and without HydraMPP for wall time,
  memory, junction counts, and feature counts.
- The published Wave 2.3.0 release does not allow HydraMPP when splice mode is
  enabled. A repository patch provides a custom single-pass splice build, but
  omits Wave's two-pass junction-rescue step. Keep that custom mode separate
  and quantify the difference; do not label it equivalent to the published
  single-node two-pass mode.
- Use a multi-node allocation only after confirming shared reference access,
  clean shutdown, and worker failure handling.

**Gate:** documented speed/resource benefit and an acceptable, understood
single-pass difference. Otherwise leave HydraMPP optional and run the validated
two-pass workflow.

### Phase 5 — Fusion discovery as a separate branch

- Benchmark a fusion caller on a positive-control dataset with known fusions,
  such as the SMC-RNA/DREAM challenge data and its evaluation resources.
- Compare at least two maintained candidates (for example, Arriba and
  STAR-Fusion) on the same positive-control reads, using each tool's supported
  alignment workflow. Do not assume Wave SAM is compatible with either caller.
  Recent evaluations show that ranking changes with assay and benchmark, so
  there is no single caller we should call universally best; choose based on
  validation results for our read type and intended use.
- If the selected caller requires STAR, make a separate fusion branch from the
  same cleaned reads. Do not silently substitute its alignments for the Wave or
  HISAT2 alignments used by the splice-graph analysis.
- Keep fusion candidates in a fusion table with breakpoints, supporting read
  evidence, caller/version, and filters. A splice-graph cycle or an unusual
  junction alone is not a gene fusion.
- Only after the positive-control benchmark passes, screen the endometriosis
  cohort. Label any candidates exploratory and review them against artifacts,
  expression, and independent samples.

### Phase 6 — Variant annotation, only when a VCF exists

- FastVEP annotates the effects of variants already represented in a VCF; it
  does not find SNPs or structural variants directly from FASTQ. A variant
  caller must produce the VCF first, and its genome build must match the FASTA
  and gene annotation supplied to FastVEP.
- Separate small variants (SNVs/indels) from structural variants and RNA fusion
  calls. A fusion caller's breakpoint table is not automatically a valid
  structural-variant VCF; only convert it when the caller provides a documented
  conversion and the resulting record semantics are correct.
- If variant discovery is needed, first choose and validate an RNA-aware
  variant caller (or use matched DNA sequencing for genome-wide variant
  discovery), produce a quality-filtered VCF, then annotate it with FastVEP.
- Keep variant calls/annotations separate from splice-junction and fusion
  outputs. RNA-seq only observes variants in expressed regions and can be
  affected by RNA editing, alignment, and expression biases.

**Gate:** validate a small set of known variants in a build-matched test VCF,
then report the caller, filters, annotation version, and RNA-only limitations.

### Phase 7 — Transcript assembly is optional and tool-dependent

- First decide whether the goal is unannotated transcript discovery, isoform
  reconstruction, or simply validating alternative splicing. These require
  different evidence and tools.
- RustyFly's public documentation describes a long-read assembly toolkit,
  including metatranscriptomic handling. The current GSE315857 input is paired-
  end short-read RNA-seq, so do not place RustyFly in this pipeline until its
  input mode is confirmed for this dataset.
- The public project named UltraHiT that could be verified is an ultrasound
  robotics model, not an RNA transcriptome assembler. Confirm Dr. White's exact
  tool/name before adding it. For short-read transcript reconstruction, select
  a supported RNA-seq assembler only if assembly answers a required question.

## Proposed data for validation and follow-up

| Use | Dataset/resource | Why it fits | Limitation |
|---|---|---|---|
| Known splicing/isoform behavior | [Lexogen SIRV sequences and data](https://www.lexogen.com/sirvs/download/) | Defined synthetic transcript isoforms and annotations help measure whether the pipeline recovers known splice structures. | Synthetic control; not a disease cohort. |
| Endometriosis replication | [GSE153739](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE153739) | Raw paired-end RNA-seq; 4 cases and 3 controls from mid-proliferative eutopic endometrium. | Very small sample count; use as exploratory replication. |
| Endometriosis splicing context | [GSE179640](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179640) | Used in a published alternative-splicing analysis of endometriosis RNA-seq. | Inspect exact sample labels and tissue compartments; don't merge unmatched groups. |
| Fusion caller validation | [SMC-RNA/DREAM evaluation resources](https://github.com/smc-rna-challenge/SMC-RNA-Eval) | Provides community challenge fusion-evaluation resources and known evaluation material. | Cancer benchmark; validates software behavior, not endometriosis biology; some data may require Synapse access. |

## Coding progress and immediate next actions

The code includes a review path for graph-excluded junctions, coordinate
matching against GENCODE exon boundaries, candidate-only arcs on the gene-locus
SVG, and a descriptive cross-sample recurrence table. It also has a Wave 2.3.0
adapter installable from crates.io, with optional Cleaver-X trimming/counts,
RastQC stages, and pair-aware PhiX filtering. A separate custom Wave patch
enables experimental HydraMPP single-pass splice mapping. STAR/Arriba fusion
and FastVEP VCF annotation wrappers are implemented as independent branches;
neither creates evidence (a fusion caller or variant caller is still required).
These extensions still need HPC and positive-control validation before they
are treated as established methods; HISAT2 remains the cohort baseline.

1. Use a sample with known PhiX contamination (or a synthetic positive control)
   to validate the optional pair filter and inspect its pair-count summary.
2. Run the Wave pipeline on one same-read HISAT2 pilot sample; review each
   RastQC report, the Cleaver-X feature-count summaries, the Wave manifest, and
   the junction/candidate outputs.
3. Generate one candidate-overlay locus SVG and check its exon intervals and
   junction coordinates against the GTF and source tables.
4. Build the cross-sample candidate recurrence summary only after the matching
   run directories and conditions are assembled; keep it descriptive.
5. Continue with SIRV truth checks and the bounded Wave/HISAT2 comparison
   before considering cohort-wide Wave processing. Run the STAR/Arriba and
   FastVEP wrappers only with validated, matching references and suitable
   positive-control inputs.

Do not start a T2T run until a matching T2T annotation and graph-node map are
assembled and reviewed.

## Tool references checked for this plan

- [Cleaver-X](https://github.com/raw-lab/cleaver-x) — fastp-compatible trimming,
  feature counting, and SAM/BAM utilities; the current repository documents
  its Wave adapter separately.
- [RastQC](https://github.com/Huang-lab/RastQC) — Rust read-QC reports and
  multi-file summaries.
- [HydraMPP](https://github.com/raw-lab/HydraMPP) — Python/SLURM distributed
  task framework, not an aligner or read filter.
- [FastVEP](https://github.com/Huang-lab/fastVEP) — variant consequence
  annotation from variant records.
- [Arriba](https://github.com/suhrig/arriba) — RNA-seq fusion caller designed
  around STAR alignments.
- [STAR-Fusion](https://github.com/STAR-Fusion/STAR-Fusion) and a [2026
  evaluation across targeted and simulated RNA-seq](https://www.frontiersin.org/journals/bioinformatics/articles/10.3389/fbinf.2026.1695973/full)
  — useful comparison candidates; rankings depend on assay and benchmark.
- [RustyFly crate documentation](https://docs.rs/rustyfly/latest/rustyfly/) and
  [UltraHiT project](https://github.com/LeapLabTHU/UltraHiT) — checked to avoid
  confusing long-read assembly with an unrelated ultrasound model.

