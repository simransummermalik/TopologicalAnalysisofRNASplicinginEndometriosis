# Explain a gene's Hodge result

The Rust `explain` command connects a case/control cycle-fraction difference to
individual junctions. It uses Splice Girl's existing Hodge decomposition and
exports an offline report, full edge contributions, per-sample evidence, and
the original observed/gradient/cycle SVG panels.

From the repository, try the **synthetic** shared-graph example:

```sh
cargo run --release -- prepare-shared --junctions examples/shared_graph/junctions.tsv --manifest examples/shared_graph/samples.tsv --genes examples/shared_graph/genes.tsv --complete-counts --minimum-edge-count 5 --minimum-samples-per-edge 4 --minimum-gene-support 50 --output target/explain-inputs
cargo run --release -- explain TRIANGLE target/explain-inputs/junctions.tsv target/explain-inputs/samples.tsv --output target/triangle-explanation
```

Open `target/triangle-explanation/report.html`. This demonstration uses invented
counts; it is not evidence of endometriosis biology. The command is local code
until a release containing it is published.

For a real gene, use the junctions and manifest exported by the configured
shared-graph workflow. Replace `GENE_ID` with the exact versioned gene ID:

```sh
splice-girl explain GENE_ID shared/junctions.tsv shared/samples.tsv --output gene-explanation
```

Every manifest sample must have data for this gene, positive total support,
passed numerical checks, and the same directed edge set. Missing samples or
edges cause an error. The command never invents zeros. Use `prepare-shared`
only after reviewing complete count exports and coverage requirements.

## What the output tells you

- `report.html`: largest junction contributions, supporting sample counts,
  group means, and expandable sample graphs displayed inside the page.
- `junction_attribution.tsv`: every edge ranked by absolute contribution.
- `sample_evidence.tsv`: counts, normalized usage, signed gradient/cycle
  values and energy shares for every sample and edge.
- `sample-0001.svg`, etc.: decomposition figures using the validated Rust
  renderer. Larger graphs stack the three panels so labels remain readable.
  The report identifies the sample associated with each file.
- `run_manifest.json`: software version, command arguments and SHA-256 input
  hashes.

Each sample receives equal weight. For edge e and sample s the share is
`cycle[s,e]^2 / sum(signal[s,*]^2)`. The group contribution is its mean in
cases minus its mean in controls. Summing contributions over all edges
reconstructs the difference in mean cycle fraction. The software checks this
identity before exporting anything.

A contribution is a mathematical attribution on the complete graph. An edge
with zero observed reads can still have a cycle component; do not interpret
that as evidence that the junction occurred. Supporting counts and sample
recurrence are shown alongside the attribution for that reason. Shared node
coordinates describe graph nodes; they are not guaranteed to be unique exon
IDs or exact donor/acceptor positions.

## What still requires research evidence

This report is descriptive. It does not produce new p-values, establish a
novel transcript or fusion, or identify disease causes. Use the existing
configured permutation/BH workflow for inferential testing, with its declared
sample design and gene family. Repeated subjects, tissue differences, coverage
and annotation ambiguity still need review. Compare Hodge results to the
existing usage and expression baselines on the same samples; a smaller p-value
alone does not establish that one method is superior.

The practical question is whether a repeatable group difference can be traced
to well-supported junction patterns and adds information beyond those simpler
baselines. That is how this feature supports evaluating usefulness and novelty;
it does not claim novelty in advance.
