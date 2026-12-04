# Optional Wave splice-aware pilot

Splice Girl now has an **optional Wave 2.3 adapter** for trying the RAW Lab
aligner on one RNA-seq sample and producing the same five-column junction TSV
used by the Rust analyzer. The established Cleaver/HISAT2 workflow remains the
project's cohort method. Wave results are a separate pilot until its junction
counts have been checked against known truth and compared fairly with HISAT2.

## What this adapter does

```text
FASTQ mates
  -> optional Cleaver/fastp cleaning
  -> Wave 2.3 splice:sr alignment, one mate at a time
  -> stream Wave SAM records into Splice Girl's annotation/counting code
  -> junctions.tsv + junction_qc.json + run_manifest.json
```

It does not retain the large SAM stream. It records the Wave version, input
checksums, settings, logs, junction-assignment QC, and the exact uniqueness
policy in the run manifest and QC file. Wave does not receive the project's
known-splice-site file; its splice mode uses its own motif and junction-rescue
logic.

## Before starting

You need a Wave 2.3 `wave` executable, the RAW Lab `cleaver` command if reads
need cleaning, Python, and a Wave `.wav2` index made from the same GRCh38
reference used for the GENCODE exon map. Wave is not bundled in this repository
or in the `splice-girl` crates.io package. The private Wave source archive is
not committed. Build and use Wave only if you have permission to access that
source and under its own CC BY-NC-4.0 terms.

Cleaver is the RAW Lab read-cleaning tool; it is not this adapter. Install it
from the authorized Cleaver-X source as described in the
[HISAT2 guide](HISAT2_GUIDE.md#1-install-and-check-tools).

## 1. Check the commands

```sh
python3 preprocessing/wave_pipeline.py check
```

This checks for `wave` and `cleaver`. If the reads are already cleaned, use
`python3 preprocessing/wave_pipeline.py check --skip-cleaning` to check Wave
only; add `--skip-cleaning` to the run command to use the supplied files as-is.

## 2. Build a Wave index once

Use the matching reference FASTA and choose a new output filename:

```sh
python3 preprocessing/wave_pipeline.py plan-index \
  --reference references/gencode_v50/GRCh38.primary_assembly.genome.fa \
  --output references/wave_grch38_v50.wav2 \
  --threads 8
```

Review the command. Then replace `plan-index` with `index` to build it. The
index command creates a neighboring manifest and log; it will not overwrite
an existing index. The FASTA, GTF, and Wave index must all describe the same
genome assembly and contig naming.

## 3. Preview one sample

```sh
python3 preprocessing/wave_pipeline.py plan \
  --sample-id SRR36710386 \
  --read1 /path/to/SRR36710386_1.fastq.gz \
  --read2 /path/to/SRR36710386_2.fastq.gz \
  --index references/wave_grch38_v50.wav2 \
  --gene-map references/hisat2_v50_pilot_nov17/junction_exon_map_shared_site.tsv \
  --output-dir preprocessing/runs/wave/SRR36710386 \
  --strandedness RF \
  --threads 8
```

`plan` checks the files, shows the aligner commands and estimates temporary
storage. It does not start cleaning, alignment, or analysis. Use a new output
directory for every run.

## 4. Run it

After the plan looks right, change `plan` to `run`:

```sh
python3 preprocessing/wave_pipeline.py run \
  --sample-id SRR36710386 \
  --read1 /path/to/SRR36710386_1.fastq.gz \
  --read2 /path/to/SRR36710386_2.fastq.gz \
  --index references/wave_grch38_v50.wav2 \
  --gene-map references/hisat2_v50_pilot_nov17/junction_exon_map_shared_site.tsv \
  --output-dir preprocessing/runs/wave/SRR36710386 \
  --strandedness RF \
  --threads 8
```

For already cleaned reads, add `--skip-cleaning`. The run writes
`junctions.tsv`, `junction_qc.json`, a manifest, and one log per Wave mate.
The junction TSV can be used with Splice Girl's ordinary `validate`,
`analyze`, or report commands. A completed run is marked `complete` in
`run_manifest.json`.

## Wave uniqueness is a separate rule

The existing HISAT2 counter requires `NH:i:1`. Wave 2.3 does not emit `NH`,
and its paired-end preset maps each mate independently without SAM mate flags.
The adapter therefore uses explicit `ZP` and `ZU` tags internally:

- the mate being processed is recorded as `ZP:Z:read1` or `ZP:Z:read2`;
- a primary is counted only if Wave emitted no secondary record for that read
  within the requested `-N` limit and its MAPQ meets `--min-mapq` (default 20);
- a reported secondary makes that read ineligible.

This means **“no alternative was reported under these settings.”** It does
not prove that the aligner exhaustively searched every possible placement,
and it is not the same rule as `NH:i:1`. The output records this policy so
Wave and HISAT2 counts are not silently treated as interchangeable. You can
change the reporting limit or MAPQ cutoff, but those settings need a reviewed
sensitivity and accuracy comparison before a biological conclusion.

## HydraMPP in this Wave version

Wave's bundled HydraMPP path cannot be used for splice-aware RNA alignment in
the supplied 2.3.0 source snapshot: its own `cmd_align_hydra` returns an error
when splice mode is enabled. The adapter deliberately does not pass HydraMPP
flags. On the university cluster, use Slurm to schedule independent sample
runs; that is separate from HydraMPP and does not distribute one Wave splice
alignment across nodes. A future Wave release would need splice-mode HydraMPP
support before this step can use it.

## Compare with HISAT2

Run both tools on the same cleaned read files and same reference. Wave does
not receive HISAT2's known-splice hints, so note that method difference. Then
compare the resulting single-sample tables:

```sh
python3 scripts/compare_junction_tables.py \
  --left /path/to/hisat2/junctions.tsv \
  --right /path/to/wave/junctions.tsv \
  --left-name HISAT2 --left-version 2.2.3 \
  --right-name Wave --right-version 2.3.0 \
  --sample-id SRR36710386 \
  --read-set-id SRR36710386-cleaned-pairs \
  --reference-id GRCh38-GENCODE50-shared-splice-site \
  --output-dir comparison-SRR36710386
```

The comparison reports agreement and support differences; it does not prove
which aligner is correct. Do not mix a Wave pilot with the frozen eight-sample
HISAT2 cohort analysis unless the team approves a method change and reruns the
full cohort consistently.
