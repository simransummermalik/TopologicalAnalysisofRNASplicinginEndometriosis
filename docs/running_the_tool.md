# Run Splice Girl from start to finish

Run commands from the repository root. No command here pushes to GitHub.
Result folders must be new; change their names for a repeat run.

## First: a complete demonstration with synthetic data

The installed tool can also run from one saved configuration: create inputs
with `splice-girl example --output demo-inputs`, then use `splice-girl check
--config demo-inputs/analysis.json` and `splice-girl run --config
demo-inputs/analysis.json`. Open `demo-inputs/configured-results/report.html`.
See the [configuration guide](configuration.md) for strict settings and real
pipeline provenance requirements. No output is written during preflight.

```sh
cargo build --release
cargo run --release -- stats examples/demo/all_genes.tsv \
  examples/demo/manifest.tsv --genes examples/demo/stats_genes.tsv \
  --family synthetic-demo --alternative two-sided --design independent \
  --min-per-group 2 --rank-by absolute-effect --output target/demo_complete
```

Open `target/demo_complete/report.html` in a browser. This needs no web server
or internet. It uses made-up junction counts for two genes and four measured
samples; the fifth manifest sample is deliberately missing and remains an
explicit exclusion. This demonstrates the software, not a disease finding.
The two raw and adjusted p-values are both 1/3; the large-looking toy effects
are not evidence of statistical significance.

## What the output files tell you

| File | Question it answers |
|---|---|
| `report.html` | What happened, including samples, graphs, tests and exclusions? |
| `sample_metrics.tsv` | What was each sample/gene's Hodge measurement? |
| `junction_components.tsv` | Which exact junctions contributed to each component? |
| `comparisons.tsv` | Which samples were included or excluded, and why? |
| `gene_summaries.tsv` | What are the case/control means and their difference? |
| `statistics.tsv` | What are the exact permutation p-values and BH-adjusted values? |
| `set_test.tsv` | Does the requested family as a whole differ? One exact gene-set test (mean absolute effect when two-sided) |
| `set_scores.tsv` | What is each sample's mean cycle fraction over the genes in the set test? |
| `baseline_metrics.tsv` | What are each eligible sample's simpler graph/count measurements? |
| `baseline_comparisons.tsv` | Do simpler measurements also differ, and do observed topologies match? |
| `gene_family.tsv` | Which original gene list and evidence annotations were supplied? |
| `rankings.tsv` | In what explicitly requested order should tested genes be inspected? |
| `run_manifest.json` | Which files, hashes, settings and command produced this run? |

Baselines are raw junction support, observed nodes, junctions, and cycle rank
(edges minus nodes plus connected components). They use the same included
samples as the Hodge comparison. Missing measurements remain missing. Raw
support is sensitive to sequencing depth and is not a gene-expression assay.
`different_review_required` flags differing observed graph topologies; this is
a prompt for coverage/annotation review, not proof of biological change.

Ranking is optional. Omit `--rank-by` to retain alphabetical tables and create
no ranking file. `absolute-effect` sorts tested genes by effect magnitude;
`adjusted-p` sorts by adjusted p-value, then effect magnitude. Exact ties use
gene ID. Untested genes are retained without ranks. Ordering never selects a
significance cutoff or approves a gene family.

When the supplied gene-family table contains symbols, risk/environment flags
or categories, these now appear directly in the statistics and ranking tables,
joined by exact versioned gene ID. The report shows the supplied symbol and
category too. Missing annotations stay blank; the full original family table
is still preserved for evidence tracing.

## Check robustness to support thresholds

```sh
python3 scripts/sensitivity.py \
  --junctions examples/demo/all_genes.tsv \
  --manifest examples/demo/manifest.tsv \
  --minimum-junction-counts 1,30 --minimum-gene-support 0,150 \
  --output-dir target/demo_sensitivity
```

These four combinations are demonstration settings. The tool filters junctions,
then checks total retained support per sample/gene and reruns the Rust Hodge
analysis. `sensitivity.tsv` retains every originally observed gene in every
scenario, including genes with no retained data; missing effects stay blank.
Each scenario saves its filtered inputs, logs and available result bundle;
the unfiltered reference bundle is saved too. The run manifest records the
grid, binary/input hashes and output checksum. This is descriptive: it does
not select the most favorable threshold, perform extra significance tests,
or replace rerunning alignments to test anchor/aligner sensitivity.

### Compare the same graph across all samples

For the proposed shared-topology method, run `splice-girl example --output
demo-inputs` after installing the CLI, then follow `demo-inputs/README.md`.
The [installed walkthrough](../examples/shared_graph/INSTALLED.md) contains
the full commands. The
[shared-graph guide](shared_graphs.md) explains input completeness, explicit
thresholds, measured zeros, missing samples and cycle eligibility.
native `splice-girl prepare-shared` and `splice-girl sensitivity` commands
prepare the shared graphs and run the seven one-factor scenarios with optional
statistics using only fully covered cyclic genes. Python and the checkout
are not needed after installation. The
study thresholds were confirmed on 2026-11-24; these commands exercise
the software without processing the human cohort.

## Then: real reads

Follow the [Cleaver/HISAT2 guide](../preprocessing/HISAT2_GUIDE.md) to prepare
the verified reference and process a local sample sheet. That produces the
same junction/manifest contract as the demo. Inspect read and alignment QC,
sample labels, exclusions and graph comparability before inference.

For smaller intermediate files, add `--storage-mode stream-bam` to the
preprocessing plan/run command. It pipes alignments into sorted BAM without
saving SAM. The adapter checks estimated disk space before starting and
retains stage logs/partial files after failures or interruptions. The
[storage guide](../preprocessing/HISAT2_GUIDE.md#save-disk-space-with-streaming-bam)
explains the reserve, memory controls and retry behavior. No existing data
are automatically deleted.

### Draw a gene locus view

`scripts/locus_view.py` makes an SVG for one sample and one gene. It lines up
the observed graph edges with literal exon intervals from the same GTF used to
build the junction map. It uses only Python's standard library; no plotting
package or web server is needed.

Use the exact GTF and gene map that were used to create the junction table.
For example, with the checked SRR36710387 pilot files in this checkout:

```sh
python3 scripts/locus_view.py \
  --junctions data/pilots/SRR36710387_real_validation_nov18/checked/junctions.tsv \
  --gene-map references/hisat2_v50_pilot_nov17/junction_exon_map.tsv \
  --gtf references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --sample SRR36710387 \
  --gene ENSG00000001084.15 \
  --output locus-SRR36710387-ENSG00000001084.15.svg
```

The reference files under `references/` are large and are not committed to
Git. On HPC, pass the reference and shared-site gene-map paths from that run.
If you want to view another gene, use its exact versioned `gene_id` from the
junction TSV. The SVG opens directly in a browser; hover over exon blocks and
junction arrows for their exact coordinates and support.

The top graph boxes are Splice Girl graph-node intervals. The transcript rows
are actual GTF exon intervals. A junction absent from the supplied map is
kept separately in each preprocessing run's `junction_candidates.tsv`, so it
does not silently enter the Hodge input. First match candidate boundaries to
genes using the matching GTF:

```sh
python3 scripts/annotate_junction_candidates.py \
  --candidates /path/to/run/junction_candidates.tsv \
  --gtf references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --output /path/to/run/junction_candidates_annotated.tsv
```

Then add uniquely gene-boundary-matched candidate arcs to the SVG with
`--annotated-candidates /path/to/run/junction_candidates_annotated.tsv`. They
are shown in amber and labeled as candidate-only; they are not part of the
Hodge result. A local junction does not prove a complete new transcript, and
this one-gene graph is not a fusion caller. Those need separate evidence and
validation.

To compare candidate junctions across completed, separately processed samples,
use the same `runs.tsv` sheet used by `preprocessing/assemble_runs.py`:

```sh
python3 scripts/summarize_junction_candidates.py \
  --samples analysis/cohort_primary/runs.tsv \
  --output-dir analysis/cohort_primary/candidate_review
```

This produces a long table of sample-level evidence and a recurrence table with
case/control counts and support among samples where each event was reported.
Because the candidate file applies the run's minimum-support filter, an absent
row is **not** treated as a biological zero. The summary is descriptive and
does not calculate p-values or call a junction novel.

## Run a separate fusion-candidate workflow

Fusion calling uses a separate STAR alignment because the Hodge junction
alignment was not produced with the fusion-caller settings. Give this command
the **cleaned paired FASTQs** from Cleaver-X and a matching STAR index, FASTA,
GTF, and Arriba reference files (blacklist, known fusions, and protein domains):

```sh
python3 scripts/run_arriba.py \
  --read1 /path/to/cleaned/SAMPLE.R1.fastq.gz \
  --read2 /path/to/cleaned/SAMPLE.R2.fastq.gz \
  --star-index /path/to/star_index \
  --gtf /path/to/matching.gtf \
  --fasta /path/to/matching_genome.fa \
  --reference-build GRCh38.p14 \
  --blacklist /path/to/arriba_blacklist.tsv.gz \
  --known-fusions /path/to/arriba_known_fusions.tsv.gz \
  --protein-domains /path/to/arriba_protein_domains.gff3 \
  --output-dir analysis/fusions/SAMPLE \
  --threads 4 --min-free-gb 20
```

The outputs are `fusions.tsv`, `fusions.discarded.tsv`, the STAR alignment and
logs, plus a manifest with commands, checksums, and tool versions. Arriba rows
are **fusion candidates**, not validated fusions. Review support and mapping
artifacts, confirm all reference files match the same genome build, and use a
known-fusion positive control before screening the cohort. This branch does
not change the sample's Splice Girl junction table or Hodge result.

## Annotate a variant VCF with FastVEP

FastVEP annotates an existing VCF. It does not discover variants from reads,
and a fusion table is not a substitute for a variant-call VCF. After a separate
validated caller has made a VCF, annotate it with the exact matching GFF3 and
reference FASTA:

```sh
python3 scripts/run_fastvep.py \
  --input-vcf /path/to/called_variants.vcf \
  --gff3 /path/to/matching_annotation.gff3 \
  --fasta /path/to/matching_genome.fa \
  --reference-build GRCh38 \
  --output analysis/variants/annotated.vcf \
  --log analysis/variants/fastvep.log
```

Add `--sa-dir /path/to/fastvep_databases` only when you have build-matched
supplementary databases. The output VCF contains FastVEP's `CSQ` consequence
annotations; the run manifest records inputs, versions, and output checksums.
RNA-seq variant calls cover expressed sequence and need careful filtering; an
annotation is not evidence that a variant causes endometriosis.

The gene evidence helpers are documented in
[gene_set_methods.md](gene_set_methods.md). The repository now contains
source-backed risk/environment extractions and a 661-gene candidate table;
see [the evidence status](../data/gene_sets/README.md) for completed reviews
and remaining independent spot checks. The software preserves the supplied
gene annotations; it does not invent genetic-risk or environmental-response
evidence.

## One command to check the software

```sh
python3 scripts/check_project.py
```

This runs formatting, Rust tests, strict Clippy, release build, preprocessing
tests, gene-set tests, sensitivity tests and the synthetic benchmark.
Add `--with-tools` to also execute the tiny actual Cleaver/HISAT2 batch test.
External tools must be installed first. The default check needs Cargo and
Python, with no Galaxy account or full human dataset.

## What still requires the group

The software can process inputs, but the real eight-sample analysis is not
finished: the full local FASTQ collection, reviewed preprocessing/coverage
choices and comparable cohort junction tables are still needed. The human
index, candidate evidence tables and bounded CDH11 pilot now exist; independent
evidence sign-offs remain. The inference policy is recorded in the statistics
specification, while its real-data assumptions still need review. The
[assistant-run beginner walkthrough](../beginner_test/README.md) records the
installation/demo checks; an independent human usability review, final biological
interpretation and final presentation are separate remaining
tasks. No final disease or exposure claim follows from the synthetic demo.
MIT and a separate citation request are recorded in LICENSE and CITATION.cff.
