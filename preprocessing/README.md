# RNA-seq preprocessing

**Start with the working [Cleaver/HISAT2 guide](HISAT2_GUIDE.md).**
It covers reference preparation, single-sample and sequential batch execution,
junction QC, provenance, and the actual external-tool smoke test. The notes
below describe the retained **legacy STAR prototype**, not the production adapter.

An [optional Wave 2.3 pilot adapter](WAVE_GUIDE.md) is also available for
single-sample comparison. Install its public `wave-aligner` 2.3.0 crate with
Cargo; by default the adapter trims with Cleaver-X, writes a Splice Girl
junction table, and produces Cleaver-X per-mate gene feature counts. It uses a
Wave-specific reported-candidate/MAPQ policy and is not interchangeable with
the HISAT2 cohort method. Published Wave splice mode is single-node. A separate
custom Wave source patch enables experimental HydraMPP single-pass splice
mapping; it skips Wave's two-pass junction rescue and still needs validation.
See the [Wave guide](WAVE_GUIDE.md) and the [pipeline expansion plan](../docs/dr_white_pipeline_expansion.md).

The HISAT2 adapter now offers `--storage-mode stream-bam` to avoid writing a
large SAM file, plus pre-run disk estimates and interruption logs. See the
[storage options](HISAT2_GUIDE.md#save-disk-space-with-streaming-bam); the
default `retain-sam` mode remains available.

This folder contains Splice Girl's small workflow for turning one raw FASTQ
sample into the junction table accepted by the Rust analyzer.

The original workflow described below is the **STAR-based prototype**.
The project has since selected HISAT2 for the real GSE315857 pilot, so this
runner must not be used for the full cohort as if the aligner decision had not
changed. Its annotation mapper, junction converter, and tests remain useful
for enforcing the frozen coordinate and exon-node rules while the HISAT2 pilot
workflow is maintained separately in `hisat2_pipeline.py` and
`batch_preprocessing.py`.

It uses [Cleaver-X](https://github.com/raw-lab/cleaver-x) as an external
bioinformatics tool. Cleaver-X supplies the `cleaver fastp` read-cleaning step
and `cleaver samtools index` BAM-indexing step. The local Python runner is named
`run_preprocessing.py`; it coordinates tools but is not Cleaver-X itself.

```text
raw FASTQ
  -> Cleaver-X read trimming, filtering, and JSON QC
  -> optional Bowtie2 PhiX removal
  -> STAR splice-aware alignment
  -> Cleaver-X BAM indexing
  -> project helper converts STAR junctions to a Splice Girl TSV
```

## What is implemented

- `run_preprocessing.py check` reports missing external programs.
- `run_preprocessing.py plan` validates inputs and prints the exact commands
  without processing reads.
- `run_preprocessing.py run` executes one single-end or paired-end sample and
  records the commands, settings, tool versions, and status in a manifest.
- `build_junction_gene_map.py` builds a junction-to-gene-and-exon map from
  adjacent exons in the same GTF transcript. It reads plain or `.gz` GTF files.
- `star_junctions.py` converts annotated STAR junctions into Splice Girl's
  five-column input with full exon-interval nodes and writes conversion QC as
  JSON.

## Install the command-line tools

Install the RAW Lab Cleaver-X command-line tool from its source repository:

```sh
cargo install --git https://github.com/raw-lab/cleaver-x --bin cleaver-x
export PATH="$HOME/.cargo/bin:$PATH"
cleaver-x doctor
```

The Wave pilot calls the installed `cleaver-x` command directly. The existing
HISAT2 and STAR adapters use the older `cleaver` command name, so if you use
those adapters, add the documented compatibility alias:

```sh
ln -sf "$HOME/.cargo/bin/cleaver-x" "$HOME/.cargo/bin/cleaver"
```

Do not use `cargo install cleaver` by itself: that resolves a different,
library-only crate from crates.io rather than installing the Cleaver-X binary.

The production dependencies are listed in `environment.yml` (HISAT2). Install
STAR separately only if deliberately reproducing this legacy prototype:

```sh
conda env create -f preprocessing/environment.yml
conda activate splice-girl-preprocessing
```

The legacy runner expects `cleaver` and `STAR` on `PATH`. Bowtie2 is required only
when `--phix-index` is used.

On Apple Silicon, STAR 2.7.11b may complete while reading zero input sequences.
Check STAR's `Log.final.out` before trusting an alignment. This upstream issue
is tracked at <https://github.com/alexdobin/STAR/issues/2632>. The project has
validated the HISAT2 adapter on a tiny synthetic integration fixture; a
zero-read STAR run must still be treated as failed preprocessing.

## 1. Check the computer

From the repository root:

```sh
python3 preprocessing/run_preprocessing.py check
```

If PhiX filtering will be used:

```sh
python3 preprocessing/run_preprocessing.py check --with-phix
```

## 2. Build the annotation map

The GTF must match the genome build used to create the STAR index.

```sh
python3 preprocessing/build_junction_gene_map.py \
  --gtf references/gencode_v50/gencode.v50.primary_assembly.annotation.gtf.gz \
  --output references/gencode_v50/gencode.v50.junction_exon_map.tsv
```

The map uses one-based, closed intron and exon coordinates. It directs
plus-strand exon pairs from lower to higher coordinates and minus-strand pairs
from higher to lower coordinates. The converter omits junctions that map to no
annotation or ambiguously to more than one gene/exon pair. The complete rule is
in [`docs/data_methods.md`](../docs/data_methods.md#frozen-junction-and-graph-conventions).

## 3. Preview one sample

```sh
python3 preprocessing/run_preprocessing.py plan \
  --sample-id C01 \
  --read1 data/raw/C01_R1.fastq.gz \
  --read2 data/raw/C01_R2.fastq.gz \
  --star-index references/star_index \
  --gene-map references/gencode_v50/gencode.v50.junction_exon_map.tsv \
  --output-dir preprocessing/runs/C01
```

For paired-end reads, the runner asks Cleaver-X to detect adapters from read
overlap. Add `--phix-index references/phix/phix` only when PhiX filtering is
needed and the matching Bowtie2 index exists. Junction counts use uniquely
mapped reads unless `--include-multimapping` is supplied.

## 4. Run one sample

After checking the printed plan, replace `plan` with `run`:

```sh
python3 preprocessing/run_preprocessing.py run \
  --sample-id C01 \
  --read1 data/raw/C01_R1.fastq.gz \
  --read2 data/raw/C01_R2.fastq.gz \
  --star-index references/star_index \
  --gene-map references/gencode_v50/gencode.v50.junction_exon_map.tsv \
  --output-dir preprocessing/runs/C01
```

The runner refuses to overwrite its main outputs. When every command succeeds,
the Splice Girl input is:

```text
preprocessing/runs/C01/splice_girl/C01.junctions.tsv
```

Analyze it with:

```sh
cargo run -- preprocessing/runs/C01/splice_girl/C01.junctions.tsv
```

## Output directories

| Directory | Contents |
|---|---|
| `trimmed/` | Cleaver-X-cleaned FASTQ files |
| `cleaned/` | Reads not aligned to PhiX, if that optional step is enabled |
| `aligned/` | STAR logs, sorted BAM, BAM index, and `SJ.out.tab` |
| `qc/` | Cleaver-X JSON and junction-conversion JSON |
| `splice_girl/` | Five-column junction TSV |
| `run_manifest.json` | Inputs, settings, commands, tool versions, outputs, and status |

Raw reads, references, indexes, BAM files, and run directories are excluded
from Git because they can be large. Keep their checksums and storage locations
in the sample record.
