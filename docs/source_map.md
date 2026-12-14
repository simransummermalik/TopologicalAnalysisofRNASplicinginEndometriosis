# Project source map

Updated December 3, 2026.

This file records where the documents that control the project live. It keeps
the repository honest about what is available locally and what still lives in
Overleaf or in the presentation files.

| Item | Location | Purpose | Status |
|---|---|---|---|
| Scientific proposal | [`assets/hodgetheorynew.pdf`](../assets/hodgetheorynew.pdf) | Source of the research question, Hodge approach, and planned deliverables | Available locally |
| Roadmap section | [`roadmap.tex`](../roadmap.tex) | Include-only LaTeX section intended for `\\input{roadmap}` | Available locally |
| Main proposal `.tex` | Overleaf project | Parent document, preamble, title page, and section ordering | Not present in this checkout |
| Execution roadmap | [`ROADMAP.md`](../ROADMAP.md) | Detailed phases, dependencies, and acceptance gates | Available locally |
| Task guide | [`delegations_and_tasks/tasks.md`](../delegations_and_tasks/tasks.md) | Beginner-readable task breakdown and status board | Available locally |
| Math specification | [`docs/math_spec.md`](math_spec.md) | Equations, orientation, numerical checks, and limits | Available locally |
| Data methods | [`docs/data_methods.md`](data_methods.md) | Reference genome, annotation, and junction conventions | Available locally |
| RAW Lab tool comparison | [`docs/raw_lab_tool_comparison.md`](raw_lab_tool_comparison.md) | Current fit, compatibility gaps, and a fair Wave/HISAT2 comparison plan | Available locally |
| Optional Wave pilot | [`preprocessing/WAVE_GUIDE.md`](../preprocessing/WAVE_GUIDE.md) | Install public `wave-aligner` 2.3.0 and run the single-node splice-aware pilot; optional HydraMPP needs a custom single-pass patch | Adapter implemented; not cohort-validated |
| Junction table comparison helper | [`scripts/compare_junction_tables.py`](../scripts/compare_junction_tables.py) | Summarizes exact junction overlap and read-support concordance between two standardized tables | Available locally; can compare a Wave pilot output with a HISAT2 output |

The repository does not silently recreate the missing parent proposal. When the
Overleaf source is available, record its filename, document class, packages,
and `\\input` or `\\include` structure here before editing it. The local
`roadmap.tex` inherits the parent document's style; it is not a replacement for
the full proposal.

## LaTeX handoff checklist

Before changing the proposal, copy the parent `.tex` source into a private
working checkout or export it from Overleaf, then record:

1. the main filename and folder;
2. the document class and page geometry;
3. the packages already in use;
4. the section file that includes `roadmap.tex`;
5. the command used to compile the PDF; and
6. any remaining overfull boxes or missing references.

The include-only section was compiled on November 17 with a temporary standard
`article` wrapper and `geometry` at one-inch margins using Tectonic. The
three-page preview has no overfull/underfull boxes, undefined references or
missing characters in the build log; its pages were visually inspected.
This checks the local section, not its integration with the missing Overleaf
parent. The simple compiled [roadmap preview](../roadmap-preview.pdf) is retained.
No parent proposal has been recreated.
