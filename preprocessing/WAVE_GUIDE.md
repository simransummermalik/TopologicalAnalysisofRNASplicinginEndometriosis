# Optional Wave splice-aware pilot

Splice Girl now has an **optional Wave 2.3 adapter** for trying the RAW Lab
aligner on one RNA-seq sample and producing the same five-column junction TSV
used by the Rust analyzer. The established Cleaver/HISAT2 workflow remains the
project's cohort method. Wave results are a separate pilot until its junction
counts have been checked against known truth and compared fairly with HISAT2.

## What this adapter does

```text
FASTQ mates
  -> optional RastQC raw-read reports
  -> optional Cleaver-X fastp cleaning + JSON QC
  -> optional RastQC post-cleaning reports
  -> optional pair-aware PhiX screen (remove pair if either mate maps)
  -> optional RastQC post-PhiX reports
  -> Wave 2.3 splice:sr alignment, one mate at a time
  -> temporary Wave SAM files used by Splice Girl and Cleaver-X
  -> junctions.tsv + junction_candidates.tsv + junction_qc.json
  -> Cleaver-X per-mate gene counts and assignment summaries
  -> remove temporary SAM files after both counts finish
```

The run retains cleaned FASTQs and final count outputs, but deletes the large
temporary SAM files after both counting steps succeed. It records Wave and
Cleaver-X versions, input checksums, settings, commands, logs,
junction-assignment QC, and the exact uniqueness policy in the run manifest
and QC file. Wave does not receive the project's known-splice-site file.
`junction_candidates.tsv` keeps unique, anchor-qualified observations that
were not represented as a single Hodge edge (not in the graph map, ambiguous,
or same-node). These rows are for annotation review and are not added to the
Hodge input.
Without HydraMPP, Wave uses its regular two-pass splice
mode; with HydraMPP, it uses Wave's single-pass splice mode because the
two-pass junction-rescue step is not distributed.

RastQC is an optional quality-reporting step. With `--with-rastqc`, the runner
checks raw reads before trimming and trimmed reads after Cleaver-X fastp, then
records the report files and RastQC version in the manifest. RastQC reports
quality; Cleaver-X fastp performs trimming. The adapter does not treat RastQC
warnings as an automatic pass/fail decision; review the reports before
proceeding. If `--skip-cleaning` is set, the supplied input reads are checked;
when PhiX filtering is enabled, RastQC also checks the resulting retained pairs.

PhiX removal is opt-in. Add `--phix-index PREFIX` only when library metadata or
QC supports PhiX contamination and a Bowtie2 index for PhiX174 is available.
Splice Girl screens R1 and R2 independently and removes the whole pair if
either mate aligns, keeping the two output FASTQs synchronized. The manifest
records the index checksums, commands, per-mate hits, removed/retained pair
counts, and filtered FASTQs. This uses Bowtie2; Wave itself is not used for the
contamination screen.

## Before starting

You need Wave 2.3.0, the RAW Lab `cleaver-x` command, Python, a matching
GTF/GFF annotation, and a Wave `.wav2` index made from the same GRCh38 reference
used for the GENCODE exon map. Wave is published as the `wave-aligner` crate;
installing it creates the `wave` command. It remains a separately installed
tool and is not bundled in Splice Girl's repository release or its crates.io
package. Wave is licensed CC BY-NC-4.0, so check its terms before using it in a
commercial setting.

Install the published version with Cargo:

```sh
cargo install wave-aligner --version 2.3.0 --locked
export PATH="$HOME/.cargo/bin:$PATH"
wave --version
```

Wave's splice-aware command is `wave align ... -p splice:sr`; the guide below
uses this published CLI. Wave 2.3.0 splice mode runs on one node. Use
`--threads` for the CPUs assigned to that node.

Install Cleaver-X with Cargo if it is not already available:

```sh
cargo install --git https://github.com/raw-lab/cleaver-x --bin cleaver-x
export PATH="$HOME/.cargo/bin:$PATH"
cleaver-x doctor
```

Cleaver-X trims reads and produces gene-level exon counts. Splice Girl still
produces its separate junction table for graph analysis. The gene count table
does not feed the Hodge graph calculation.

## Optional: HydraMPP with a custom Wave build

The published Wave 2.3.0 crate supports HydraMPP for ordinary read mapping, but
its splice mode rejects HydraMPP. Do not pass `--hydra-slurm` to the standard
crates.io installation for this RNA workflow. The optional patch at
[`patches/wave-2.3-hydra-single-pass-splice.patch`](patches/wave-2.3-hydra-single-pass-splice.patch)
changes Wave source to allow HydraMPP in **single-pass splice mode**. It is a
custom build, not the published crates.io binary, and it omits Wave's two-pass
junction-rescue stage. Use the ordinary single-node mode above unless a
multi-node run is needed and this custom build has been validated.

The patch is tied to the exact 2.3.0 release. Download that public crate source
so the patch does not accidentally apply to a different Wave version:

```sh
mkdir -p wave-2.3.0-hydra-source
curl -L https://crates.io/api/v1/crates/wave-aligner/2.3.0/download \
  -o wave-aligner-2.3.0.crate
tar -xzf wave-aligner-2.3.0.crate \
  -C wave-2.3.0-hydra-source --strip-components=1
cd wave-2.3.0-hydra-source
patch --dry-run -p1 \
  < /path/to/TopologicalAnalysisofRNASplicinginEndometriosis/preprocessing/patches/wave-2.3-hydra-single-pass-splice.patch
patch -p1 \
  < /path/to/TopologicalAnalysisofRNASplicinginEndometriosis/preprocessing/patches/wave-2.3-hydra-single-pass-splice.patch
cargo build --release --locked
export PATH="$PWD/target/release:$PATH"
wave --version
wave --help | head -n 3
```

The patched top-level help must include `Splice Girl Hydra single-pass splice
patch`; Splice Girl checks this marker before accepting HydraMPP mode. Use the
patched binary from a Slurm allocation with more than one node. The reference
index must be readable at the same path on every node. Splice Girl adds
`--single-pass` automatically when `--hydra-slurm` is used:

```sh
python3 preprocessing/wave_pipeline.py plan \
  --sample-id SRR36710386 \
  --read1 /path/to/SRR36710386_1.fastq.gz \
  --read2 /path/to/SRR36710386_2.fastq.gz \
  --index references/wave_grch38_v50.wav2 \
  --gene-map references/hisat2_v50_pilot_nov17/junction_exon_map_shared_site.tsv \
  --annotation references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --output-dir preprocessing/runs/wave-hydra/SRR36710386 \
  --strandedness RF --threads "$SLURM_CPUS_PER_TASK" \
  --hydra-slurm "$SLURM_JOB_NODELIST" \
  --hydra-cpus "$SLURM_CPUS_ON_NODE"
```

Review the plan, then change `plan` to `run`. The manifest records that
HydraMPP was used and that Wave's junction-rescue pass was omitted. Compare
this single-pass result separately from Wave's default two-pass result and
HISAT2; do not treat them as identical methods.

## 1. Check the commands

```sh
python3 preprocessing/wave_pipeline.py check
```

This checks for `wave` version 2.3.0 and `cleaver-x`. Cleaver-X remains
required when `--skip-cleaning` is used because it creates the gene feature
counts; that option skips only trimming.

When RastQC will be used, include it in preflight:

```sh
python3 preprocessing/wave_pipeline.py check --with-rastqc
```

RastQC is available from Bioconda with `conda install -c bioconda rastqc`, or
from its [upstream project](https://github.com/Huang-lab/RastQC). It is a
separate program and is not bundled with Splice Girl.

If the optional PhiX screen is approved, also check for Bowtie2:

```sh
python3 preprocessing/wave_pipeline.py check --with-phix
```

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
  --annotation references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --output-dir preprocessing/runs/wave/SRR36710386 \
  --strandedness RF \
  --threads 8 \
  --with-rastqc
```

`plan` checks the files, shows the aligner commands and estimates temporary
storage. It does not start cleaning, alignment, or analysis. Use a new output
directory for every run.

## 4. Run it

After the plan looks right, change `plan` to `run`:

When PhiX contamination is supported by the library metadata or QC, add
`--phix-index references/phix/phix` to both commands. Leave it out otherwise.

```sh
python3 preprocessing/wave_pipeline.py run \
  --sample-id SRR36710386 \
  --read1 /path/to/SRR36710386_1.fastq.gz \
  --read2 /path/to/SRR36710386_2.fastq.gz \
  --index references/wave_grch38_v50.wav2 \
  --gene-map references/hisat2_v50_pilot_nov17/junction_exon_map_shared_site.tsv \
  --annotation references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --output-dir preprocessing/runs/wave/SRR36710386 \
  --strandedness RF \
  --threads 8 \
  --with-rastqc
```

For already cleaned reads, add `--skip-cleaning`. The run writes
`junctions.tsv`, `junction_candidates.tsv`, `junction_qc.json`,
`feature_counts.read1.tsv` and its
assignment summary, plus the corresponding read2 files for paired-end data.
With `--phix-index`, it also retains `phix_filtered.R1.fastq.gz`,
`phix_filtered.R2.fastq.gz`, and `phix_filter.json` with per-mate hit and
removed/retained pair counts.
It also writes a manifest and logs for cleaning, each Wave mate, and feature
counting. The junction TSV can be used with Splice Girl's ordinary
`validate`, `analyze`, or report commands. A completed run is marked `complete`
in `run_manifest.json`.

Cleaver-X counts exon overlaps grouped by `gene_id`, using the same GTF/GFF
annotation supplied in `--annotation`. It writes a separate count table and
assignment summary for each Wave mate. The selected `--strandedness` is mapped
to Cleaver-X's `--stranded` setting for each mate (for example, RF uses reverse
strand for read1 and forward strand for read2). Wave maps paired mates
independently and does not write paired-end SAM flags, so these are
**read-alignment counts**, not fragment counts. Keep that distinction when
comparing them with tools that count paired fragments. The `.summary` files
report Cleaver-X's assigned and unassigned categories. Cleaver-X applies its
own feature-count assignment rules to the raw Wave SAM; it does not use Splice
Girl's junction-specific “no secondary reported” filter. These counts are a
complementary gene-level output; Splice Girl's Hodge decomposition uses the
junction table, not these count tables.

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

## HydraMPP and splice rescue

HydraMPP distributes read batches. Wave's splice mapper can map each batch in
single-pass mode, but its two-pass junction database is run-wide and the
supplied HydraMPP path does not distribute that rescue stage. The compatibility
patch makes this limitation explicit: HydraMPP with splice mode requires
`--single-pass`. Short junction-overhang reads that the second pass might
rescue can therefore differ. Record the mode and validate it against known
truth before using its counts in a biological comparison.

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
