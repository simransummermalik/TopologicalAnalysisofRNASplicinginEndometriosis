//! Descriptive attribution of a group cycle-fraction difference to junctions.
//! For each sample, edge shares c_e^2 / ||f||^2 sum to its cycle fraction.
//! Equal sample weights preserve the biological sample as the comparison unit.
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

use crate::GroupResult;
use crate::manifest::{Condition, SampleRecord};

#[derive(Debug)]
pub struct Attribution {
    pub from: String,
    pub to: String,
    pub case_share: f64,
    pub control_share: f64,
    pub case_count: f64,
    pub control_count: f64,
    pub case_usage: f64,
    pub control_usage: f64,
    pub case_supported: usize,
    pub control_supported: usize,
}
impl Attribution {
    pub fn difference(&self) -> f64 {
        self.case_share - self.control_share
    }
}

#[derive(Debug)]
pub struct Explanation {
    pub edges: Vec<Attribution>,
    pub case_n: usize,
    pub control_n: usize,
    pub case_fraction: f64,
    pub control_fraction: f64,
    pub reconstruction_error: f64,
}

pub fn attribute(
    results: &[GroupResult],
    manifest: &[SampleRecord],
) -> Result<Explanation, String> {
    if results.is_empty() {
        return Err("no results for selected gene".into());
    }
    let samples: BTreeMap<_, _> = manifest
        .iter()
        .map(|s| (s.sample_id.as_str(), s.condition))
        .collect();
    let result_ids: BTreeSet<_> = results.iter().map(|r| r.sample_id.as_str()).collect();
    if samples.len() != manifest.len()
        || result_ids.len() != results.len()
        || result_ids != samples.keys().copied().collect()
    {
        return Err("every manifest sample must have exactly one result for this gene; missing samples cannot be treated as zero".into());
    }
    let gene = &results[0].gene_id;
    let topology = |r: &GroupResult| -> Vec<(String, String)> {
        r.graph
            .edges
            .iter()
            .map(|e| (r.graph.nodes[e.from].clone(), r.graph.nodes[e.to].clone()))
            .collect()
    };
    let template = topology(&results[0]);
    let mut sums = vec![[0.0; 8]; template.len()];
    let mut ns = [0usize; 2];
    let mut fractions = [0.0; 2];
    for r in results {
        if &r.gene_id != gene || topology(r) != template {
            return Err("samples must use the same gene and directed edge set; use prepare-shared with reviewed complete counts first".into());
        }
        if !r.decomposition.checks.passed {
            return Err(format!("{}: mathematical checks failed", r.sample_id));
        }
        let energy: f64 = r.graph.signal.iter().map(|v| v * v).sum();
        if !energy.is_finite() || energy <= 0.0 {
            return Err("positive finite signal energy required".into());
        }
        let group = if samples[r.sample_id.as_str()] == Condition::Case {
            0
        } else {
            1
        };
        ns[group] += 1;
        fractions[group] += r.decomposition.cycle_fraction;
        for (i, edge) in r.graph.edges.iter().enumerate() {
            let cycle = r.decomposition.cycle[i];
            sums[i][group * 4] += cycle * cycle / energy;
            sums[i][group * 4 + 1] += edge.count;
            sums[i][group * 4 + 2] += r.graph.signal[i];
            sums[i][group * 4 + 3] += if edge.count > 0.0 { 1.0 } else { 0.0 };
        }
    }
    if ns.contains(&0) {
        return Err("at least one case and one control required".into());
    }
    let mut edges: Vec<_> = template
        .into_iter()
        .zip(sums)
        .map(|((from, to), s)| Attribution {
            from,
            to,
            case_share: s[0] / ns[0] as f64,
            control_share: s[4] / ns[1] as f64,
            case_count: s[1] / ns[0] as f64,
            control_count: s[5] / ns[1] as f64,
            case_usage: s[2] / ns[0] as f64,
            control_usage: s[6] / ns[1] as f64,
            case_supported: s[3] as usize,
            control_supported: s[7] as usize,
        })
        .collect();
    let case_fraction = fractions[0] / ns[0] as f64;
    let control_fraction = fractions[1] / ns[1] as f64;
    let reconstruction_error = (edges.iter().map(Attribution::difference).sum::<f64>()
        - (case_fraction - control_fraction))
        .abs();
    if !reconstruction_error.is_finite() || reconstruction_error > 1e-8 {
        return Err("junction contributions failed to reconstruct group difference".into());
    }
    edges.sort_by(|a, b| {
        b.difference()
            .abs()
            .total_cmp(&a.difference().abs())
            .then(a.from.cmp(&b.from))
            .then(a.to.cmp(&b.to))
    });
    Ok(Explanation {
        edges,
        case_n: ns[0],
        control_n: ns[1],
        case_fraction,
        control_fraction,
        reconstruction_error,
    })
}

fn esc(value: &str) -> String {
    value
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&#39;")
}

/// Export a plain academic report, every sample's decomposition and full TSVs.
pub fn write_bundle(
    output: &Path,
    results: &[GroupResult],
    manifest: &[SampleRecord],
) -> Result<(), String> {
    let explanation = attribute(results, manifest)?;
    fs::create_dir(output)
        .map_err(|e| format!("use a new output folder {}: {e}", output.display()))?;
    let write =
        |name: &str, data: String| fs::write(output.join(name), data).map_err(|e| e.to_string());
    let mut tsv = String::from(
        "rank\tfrom\tto\tcase_mean_count\tcontrol_mean_count\tcase_supported_samples\tcontrol_supported_samples\tcase_mean_usage\tcontrol_mean_usage\tcase_energy_share\tcontrol_energy_share\tcontribution_case_minus_control\n",
    );
    let mut body = format!(
        "<h1>Junction explanation: {}</h1><p>{} cases; {} controls. Mean cycle fraction: {:.6} versus {:.6}. Difference (case minus control): <strong>{:+.6}</strong>.</p><p>This is a descriptive attribution on a common graph. Each edge contributes its squared cycle component divided by that sample’s total signal energy. Contributions sum to the group difference (error {:.2e}). They are mathematical contributions, not percentages of reads or evidence of causation.</p><p>Ranking shows where the calculated difference sits. It does not test significance, annotation novelty, or confirm a transcript or fusion. Small cohorts and differences in coverage require follow-up.</p><p><a href=\"junction_attribution.tsv\">Download all junction contributions</a> · <a href=\"sample_evidence.tsv\">Download per-sample evidence</a> · <a href=\"run_manifest.json\">Run settings and input checksums</a></p>",
        esc(&results[0].gene_id),
        explanation.case_n,
        explanation.control_n,
        explanation.case_fraction,
        explanation.control_fraction,
        explanation.case_fraction - explanation.control_fraction,
        explanation.reconstruction_error
    );
    body.push_str("<h2>Junctions driving the difference</h2><p>Top 20 by absolute contribution; all edges are in the download. A positive contribution raises the case mean relative to control; a negative contribution lowers it. Signs depend on the full graph.</p><table><thead><tr><th>Connection</th><th>Contribution</th><th>Mean count<br>case / control</th><th>Samples with reads<br>case / control</th><th>Mean junction usage<br>case / control</th></tr></thead><tbody>");
    for (i, e) in explanation.edges.iter().enumerate() {
        tsv.push_str(&format!(
            "{}\t{}\t{}\t{:.10}\t{:.10}\t{}\t{}\t{:.10}\t{:.10}\t{:.10}\t{:.10}\t{:.10}\n",
            i + 1,
            e.from,
            e.to,
            e.case_count,
            e.control_count,
            e.case_supported,
            e.control_supported,
            e.case_usage,
            e.control_usage,
            e.case_share,
            e.control_share,
            e.difference()
        ));
        if i < 20 {
            body.push_str(&format!("<tr><td>{}<br>→ {}</td><td>{:+.6}</td><td>{:.1} / {:.1}</td><td>{}/{} / {}/{}</td><td>{:.4} / {:.4}</td></tr>", esc(&e.from), esc(&e.to), e.difference(), e.case_count, e.control_count, e.case_supported, explanation.case_n, e.control_supported, explanation.control_n, e.case_usage, e.control_usage));
        }
    }
    body.push_str("</tbody></table><h2>Inspect individual samples</h2><p>Expand a sample to view its graph here, or open the SVG at full size. The three panels use the same edge IDs. Sample evidence retains raw counts and signed components; one junction alone does not establish a transcript.</p>");
    let mut evidence = String::from(
        "sample_id\tcondition\tgene_id\tfrom\tto\tcount\tusage\tgradient\tcycle\tcycle_energy_share\n",
    );
    let condition: BTreeMap<_, _> = manifest
        .iter()
        .map(|s| (s.sample_id.as_str(), s.condition))
        .collect();
    for (i, r) in results.iter().enumerate() {
        let filename = format!("sample-{:04}.svg", i + 1);
        crate::visualize::write_svg(&output.join(&filename), r)?;
        let total_support: f64 = r.graph.edges.iter().map(|e| e.count).sum();
        body.push_str(&format!(
            "<details class=\"sample-graph\"><summary>{} ({}) · cycle fraction {:.4} · junction support {:.0}</summary><figure><a href=\"{}\"><img src=\"{}\" alt=\"Splice graph decomposition for sample {}\" loading=\"lazy\"></a><figcaption>Observed junction signal, gradient component, and cycle component. Open the image at full size to zoom.</figcaption></figure><p><a href=\"{}\">Open SVG at full size</a></p></details>",
            esc(&r.sample_id),
            condition[r.sample_id.as_str()],
            r.decomposition.cycle_fraction,
            total_support,
            filename,
            filename,
            esc(&r.sample_id),
            filename,
        ));
        let energy: f64 = r.graph.signal.iter().map(|s| s * s).sum();
        for (j, edge) in r.graph.edges.iter().enumerate() {
            evidence.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{:.10}\t{:.10}\t{:.10}\t{:.10}\t{:.10}\n",
                r.sample_id,
                condition[r.sample_id.as_str()],
                r.gene_id,
                r.graph.nodes[edge.from],
                r.graph.nodes[edge.to],
                edge.count,
                r.graph.signal[j],
                r.decomposition.gradient[j],
                r.decomposition.cycle[j],
                r.decomposition.cycle[j].powi(2) / energy
            ));
        }
    }
    write("junction_attribution.tsv", tsv)?;
    write("sample_evidence.tsv", evidence)?;
    write(
        "report.html",
        format!(
            "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>Junction explanation</title><style>body{{font:16px/1.55 Georgia,'Times New Roman',serif;color:#111;background:#fff;max-width:1120px;margin:36px auto;padding:0 24px}}h1{{font-size:28px;line-height:1.2}}h2{{font-size:22px;margin-top:2rem;border-bottom:1px solid #111;padding-bottom:.3rem}}table{{border-collapse:collapse;width:100%;font-size:14px}}td,th{{padding:9px;text-align:left;vertical-align:top;border-bottom:1px solid #ccc;overflow-wrap:anywhere}}a{{color:#111}}.sample-graph{{padding:.65rem 0;border-bottom:1px solid #bbb}}summary{{cursor:pointer;padding:.35rem 0}}figure{{margin:1rem 0}}figure img{{display:block;width:100%;height:auto;border:1px solid #aaa}}figcaption{{font-size:14px;color:#444;margin-top:.4rem}}@media(max-width:700px){{body{{margin:20px auto;padding:0 14px}}table{{font-size:12px}}td,th{{padding:6px}}}}@media print{{body{{margin:0;font-size:11pt}}.sample-graph{{break-inside:avoid}}}}</style></head><body><main>{body}</main></body></html>"
        ),
    )
}

pub fn run_command(args: &[String]) -> Result<(), String> {
    if args.len() != 5 || args[3] != "--output" {
        return Err("usage: splice-girl explain <GENE_ID> <shared-junctions.tsv> <manifest.tsv> --output <new-folder>".into());
    }
    let provenance = serde_json::json!({
        "software_version": env!("CARGO_PKG_VERSION"),
        "method": "mean per-sample squared cycle component / signal energy; case minus control",
        "gene_id": args[0],
        "arguments": args,
        "inputs": [
            {"path": args[1], "sha256": crate::output::sha256_file(Path::new(&args[1]))?},
            {"path": args[2], "sha256": crate::output::sha256_file(Path::new(&args[2]))?}
        ],
        "inference": "descriptive; no significance test performed",
        "annotation_novelty": "not assessed"
    });
    let manifest = crate::manifest::parse_manifest(Path::new(&args[2]))?;
    let rows = crate::parser::parse_tsv(Path::new(&args[1]))?
        .into_iter()
        .filter(|r| r.gene_id == args[0])
        .collect();
    let results = crate::analyze_junctions(rows)?;
    write_bundle(Path::new(&args[4]), &results, &manifest)?;
    fs::write(
        Path::new(&args[4]).join("run_manifest.json"),
        serde_json::to_string_pretty(&provenance).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    println!("Junction explanation saved: {}/report.html", args[4]);
    Ok(())
}
