//! Library entry point tying the pipeline together: parsed junctions ->
//! per-(sample, gene) graphs -> Hodge decomposition. `main.rs` is a thin
//! CLI wrapper around `analyze_junctions`.
pub mod annotations;
pub mod audit;
pub mod baselines;
pub mod compare;
pub mod explain;
pub mod fdr;
pub mod graph;
pub mod hodge;
pub mod manifest;
pub mod matrix;
pub mod output;
pub mod parser;
pub mod permutation;
pub mod ranking;
pub mod report;
pub mod shared;
pub mod statistics;
pub mod visualize;

use std::collections::BTreeMap;

use graph::SpliceGraph;
use hodge::{Decomposition, decompose};
use parser::Junction;

/// The graph and decomposition computed for one sample's one gene.
#[derive(Debug)]
pub struct GroupResult {
    pub sample_id: String,
    pub gene_id: String,
    pub graph: SpliceGraph,
    pub decomposition: Decomposition,
}

/// Groups junction rows by (sample_id, gene_id) — the decomposition is
/// always computed within a single sample/gene, never pooled across
/// samples — then builds a graph and runs the decomposition for each group.
pub fn analyze_junctions(junctions: Vec<Junction>) -> Result<Vec<GroupResult>, String> {
    let mut groups: BTreeMap<(String, String), Vec<Junction>> = BTreeMap::new();

    for junction in junctions {
        groups
            .entry((junction.sample_id.clone(), junction.gene_id.clone()))
            .or_default()
            .push(junction);
    }

    let mut results = Vec::with_capacity(groups.len());
    for ((sample_id, gene_id), rows) in groups {
        let graph = SpliceGraph::from_junctions(&rows).map_err(|error| {
            format!("could not build graph for sample '{sample_id}', gene '{gene_id}': {error}")
        })?;
        let decomposition = decompose(&graph).map_err(|error| {
            format!(
                "Hodge decomposition failed for sample '{sample_id}', gene '{gene_id}': {error}; inspect this sample/gene graph and its junction counts"
            )
        })?;
        results.push(GroupResult {
            sample_id,
            gene_id,
            graph,
            decomposition,
        });
    }

    Ok(results)
}
