# Comparing Splice Girl with RAW Lab tools

**Status: an optional Wave 2.3.0 single-sample splice pilot adapter and a
separate HydraMPP compatibility patch are implemented. The standard published
Wave crate supports the adapter's single-node splice path; the experimental
HydraMPP splice path needs a custom patched build and has not been validated on
the cohort.** Wave 2.3.0 is published on crates.io as `wave-aligner`; its CLI is
`wave`. The local source snapshot `gitignore/wave-main-2.zip` is retained for
development comparison only, not required to install or run the standard pilot.

## What each tool does

| Tool | Job in this project | Current status |
|---|---|---|
| **Splice Girl** | Takes a junction table, builds gene-level splice graphs, calculates gradient and cycle components, and writes summaries/reports. | Its analysis starts after junction counting. It does not align FASTQ reads. |
| **Cleaver / Cleaver-X** | Runs read-processing utilities used by the existing preprocessing path. The current guide calls `cleaver fastp` and `cleaver samtools`; HISAT2 performs the cohort splice-aware alignment. | Cleaver commands are already used by the Cleaver/HISAT2 pipeline. The optional Wave pilot can use Cleaver for trimming. |
| **HISAT2** | Maps RNA-seq reads to the human reference and supplies SAM records used by the junction counter. The production configuration also gives HISAT2 known splice sites. | Current alignment path for the project’s real-data workflow. |
| **Wave 2.3.0** | An alternative read aligner. The optional `preprocessing/wave_pipeline.py` adapter runs its `splice:sr` preset and streams SAM records into Splice Girl's junction counter. | Implemented for single-sample pilots; not validated on the full cohort and not the frozen study method. |
| **HydraMPP** | Distributes Wave read batches across processes or Slurm nodes; it is not a read aligner or a splice-event caller. | The published Wave 2.3.0 release rejects HydraMPP when splice mode is enabled. An optional patch in this repository adds a custom single-pass splice path; the global junction-rescue pass is not distributed. This custom mode still needs real-data validation. |
| **SpliceLogic** | Finds named alternative-splicing events from transcript sets or differential-transcript-usage results. | A possible downstream comparison after transcript-level quantification/event inputs exist. It cannot consume Splice Girl's junction TSV as if it were a transcript set. |

References: [Cleaver-X](https://github.com/raw-lab/cleaver-x),
[HydraMPP-Rust](https://github.com/raw-lab/hydraMPP-Rust),
[SpliceLogic](https://github.com/thelovelab/splicelogic), [Wave on
crates.io](https://crates.io/crates/wave-aligner), and the [public Wave
source](https://github.com/raw-lab/wave-aligner).

## Wave compatibility findings

The published Wave crate is version 2.3.0 and declares the `CC-BY-NC-4.0`
license. Its README describes an Illumina splice-aware command using the
`splice:sr` preset, and says paired mates are mapped independently. The local
README's speed and accuracy figures are from the authors' simulated chr21
benchmark: 1,000,000 single-end 150-base reads, two threads, known read truth,
and no annotation supplied to the aligners. Those are useful motivation to
test Wave; they are not Splice Girl results and do not predict performance or
accuracy on our paired-end GSE315857 samples.

There is a concrete SAM-format gap:

- Splice Girl's [`sam_junctions.py`](../preprocessing/sam_junctions.py)
  counts primary alignments with `NH:i:1` and a transcript-strand `XS` tag.
- The inspected Wave SAM writer emits alignment tags such as `NM` and `AS`, and
  the splice mode can emit `XS`; it does not emit `NH`.
- Wave's default `best_n` is zero, so it does not report secondary alignments by
  default. An absent secondary record therefore cannot be treated as proof
  that an alignment is unique.

The adapter handles the format gap without relabeling Wave alignments as
`NH:i:1`. It runs R1 and R2 separately, uses Wave's query-grouped SAM output to
exclude a read when a secondary was reported under the configured `-N` cap,
requires a configurable MAPQ floor (default 20), and adds private `ZU` and
`ZP` tags for the existing counter. The manifest calls this “no alternative
reported under these settings.” It is not exhaustive proof of uniqueness and
must not be treated as equivalent to the HISAT2 `NH:i:1` filter. Wave's `XS`
strand tag is used when present; records without it are excluded by the shared
counter. Supplementary records remain excluded, and junction annotation uses
the same frozen map. The SAM stream is not retained.

The adapter is an **optional technical pilot**, not evidence that Wave matches
HISAT2 on the cohort. Its pilot must compare junctions, assignment/QC rates,
strand checks, and Hodge summaries under an explicitly named method.

## A fair comparison plan

Keep the current HISAT2 pipeline as the baseline while comparing tools. Use a
bounded, reproducible pilot before considering a pipeline change.

1. **Use the same reads.** Run both aligners on the same cleaned R1/R2 files.
   Record the sample/accession and SHA-256 for each mate file. The comparison
   helper records the junction-table hashes; its `read_set_id` is a label, not
   proof that the two runs received identical reads.
2. **Use the same genome and graph rules.** Both runs should map to the same
   verified GRCh38.p14 primary-assembly FASTA. Produce junctions with the same
   annotation, `shared-splice-site` node map, strand policy, and edge-counting
   rules. The current Wave snapshot does not accept the project's known-splice
   annotation, while the production HISAT2 run does. Keep those native-method
   results clearly labeled; optionally add a separate HISAT2 run without known
   splice sites to show the effect of that guidance.
3. **Measure resources separately.** On the same HPC allocation, record
   aligner version, command, thread count, wall time, and peak memory. Report
   reference-index construction time separately from mapping time. Repeat each
   timing run under the same conditions; don't compare a small local benchmark
   or a simulated single-end run with a full paired-end cohort run.
4. **Measure accuracy only where truth is known.** Use a small simulated
   paired-end splice dataset with known read origins and junctions to calculate
   mapping and junction precision/recall. On real samples, compare agreement
   and QC; there is no complete truth set to tell us which aligner's different
   junction is correct.
5. **Compare junction tables, then Hodge summaries.** Once both tools produce
   the five-column Splice Girl table, use the helper below for exact edge
   overlap and count concordance. Keep the Wave-specific eligibility policy
   visible; do not describe it as the HISAT2 uniqueness rule. Then analyze both
   tables with the same Splice Girl configuration and compare
   per-gene graph eligibility and cycle fractions. A difference in Hodge output
   may come from alignment/counting differences; it is not itself evidence that
   one aligner is more accurate or that a gene is associated with endometriosis.
6. **Treat SpliceLogic as a separate downstream check.** It needs transcript
   sets or transcript-level usage results. If the team later produces those
   inputs, compare its event-level gene/event calls with Splice Girl's graph
   candidates and describe where the methods agree or differ. This is a
   complementary analysis, not a direct speed or accuracy comparison of
   aligners.

## Junction-table comparison helper

[`scripts/compare_junction_tables.py`](../scripts/compare_junction_tables.py)
compares two already-standardized, single-sample Splice Girl TSVs. Example:

```sh
python3 scripts/compare_junction_tables.py \
  --left path/to/hisat2/junctions.tsv \
  --right path/to/wave/junctions.tsv \
  --left-name HISAT2 --left-version 2.2.3 \
  --right-name Wave --right-version 2.3.0 \
  --sample-id SRR_SAMPLE --read-set-id SRR_SAMPLE-cleaned-pairs \
  --reference-id GRCh38.p14-GENCODE50-shared-splice-site \
  --output-dir comparison-SRR_SAMPLE
```

The output directory must be new. The helper writes:

- `comparison.json`: tool labels, supplied sample/reference labels, input TSV
  hashes, exact junction overlap, support totals, support-weighted Jaccard,
  and count agreement across shared junctions;
- `junction_comparison.tsv`: one row per junction in either input, with each
  tool's count and whether the junction was shared or unique to one table.

These are **concordance** summaries. The script does not read FASTQ or SAM,
verify that read/reference labels are true, normalize counts, generate Hodge
graphs, calculate a case-control test, or determine biological significance.
Its Pearson correlation is calculated only over exact shared junctions, so it
should be read alongside the exclusive-junction counts and Jaccard values.

## Install and license boundary

Install Wave for the optional pilot with `cargo install wave-aligner --version
2.3.0 --locked`; this provides the `wave` executable. Splice Girl calls that
external executable and does not bundle the Wave binary or library in its own
crate. Wave's CC-BY-NC-4.0 license is noncommercial; check its terms before
using it in a commercial setting. Cleaver-X and HydraMPP also have separate
licenses and installation steps.

## HydraMPP splice mode: implementation boundary

The published Wave 2.3.0 Hydra implementation rejects splice mode. The patch at
[`preprocessing/patches/wave-2.3-hydra-single-pass-splice.patch`](../preprocessing/patches/wave-2.3-hydra-single-pass-splice.patch)
enables distributed **single-pass** Wave splice mapping: each worker maps its
own read batch with Wave's splice-aware mapper, and the host restores input
order. It also sends the splice flag and maximum-intron setting to the workers.
The run-wide two-pass junction database and rescue of short junction-overhang
reads are deliberately not distributed. The Splice Girl adapter therefore
adds `--single-pass` when HydraMPP Slurm mode is requested and records the
rescue-pass setting in its manifest. Users need a Wave 2.3.0 source checkout to
apply and build this patch; it is not the standard crates.io binary. See the
[Wave pilot guide](../preprocessing/WAVE_GUIDE.md) for installation and build
steps. Treat HydraMPP single-pass and Wave's default two-pass output as distinct
methods until benchmarked against known truth.
