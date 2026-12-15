use splice_girl::{
    analyze_junctions, explain::attribute, manifest::parse_manifest_text, parser::parse_tsv_text,
};

fn inputs(
    scale: f64,
) -> (
    Vec<splice_girl::GroupResult>,
    Vec<splice_girl::manifest::SampleRecord>,
) {
    // One case with a measured zero and one control with equal edge usage.
    let text = format!(
        "sample_id\tgene_id\tfrom\tto\tcount\nc\tG\tA\tB\t{}\nc\tG\tA\tC\t0\nc\tG\tB\tC\t{}\nn\tG\tA\tB\t10\nn\tG\tA\tC\t10\nn\tG\tB\tC\t10\n",
        10.0 * scale,
        10.0 * scale
    );
    (
        analyze_junctions(parse_tsv_text(&text).unwrap()).unwrap(),
        parse_manifest_text("sample_id\tcondition\nc\tcase\nn\tcontrol\n").unwrap(),
    )
}
#[test]
fn junction_shares_reconstruct_difference_with_measured_zero() {
    let (r, m) = inputs(1.0);
    let e = attribute(&r, &m).unwrap();
    assert!(e.reconstruction_error < 1e-12);
    // For triangle [1/2,0,1/2], fraction=2/3; [1/3,1/3,1/3], fraction=1/9.
    assert!((e.case_fraction - 2.0 / 3.0).abs() < 1e-12);
    assert!((e.control_fraction - 1.0 / 9.0).abs() < 1e-12);
    let zero = e
        .edges
        .iter()
        .find(|e| e.from == "A" && e.to == "C")
        .unwrap();
    assert_eq!(zero.case_supported, 0);
    assert!(zero.case_share > 0.0); // Attribution is graph math, not observed reads.
}
#[test]
fn depth_scaling_preserves_shares_and_swapping_groups_reverses_effect() {
    let (r, m) = inputs(1.0);
    let a = attribute(&r, &m).unwrap();
    let (r, mut m) = inputs(100.0);
    let b = attribute(&r, &m).unwrap();
    for (a, b) in a.edges.iter().zip(&b.edges) {
        assert!((a.difference() - b.difference()).abs() < 1e-12);
    }
    for s in &mut m {
        s.condition = match s.condition {
            splice_girl::manifest::Condition::Case => splice_girl::manifest::Condition::Control,
            _ => splice_girl::manifest::Condition::Case,
        };
    }
    let c = attribute(&r, &m).unwrap();
    assert!(
        (c.case_fraction - c.control_fraction + a.case_fraction - a.control_fraction).abs() < 1e-12
    );
}
#[test]
fn missing_samples_and_different_topologies_are_rejected() {
    let (mut r, m) = inputs(1.0);
    r[0].graph.nodes[0] = "different".into();
    assert!(attribute(&r, &m).unwrap_err().contains("same gene"));
    r.pop();
    assert!(
        attribute(&r, &m)
            .unwrap_err()
            .contains("every manifest sample")
    );
}

#[test]
fn report_exports_evidence_and_safe_graph_links_without_overwriting() {
    let (mut r, m) = inputs(1.0);
    for result in &mut r {
        result.gene_id = "<unsafe&gene>".into();
    }
    let output = std::env::temp_dir().join(format!("sg-explain-{}", std::process::id()));
    splice_girl::explain::write_bundle(&output, &r, &m).unwrap();
    let html = std::fs::read_to_string(output.join("report.html")).unwrap();
    assert!(html.contains("&lt;unsafe&amp;gene&gt;"));
    assert!(!html.contains("<unsafe&gene>"));
    for name in [
        "junction_attribution.tsv",
        "sample_evidence.tsv",
        "sample-0001.svg",
        "sample-0002.svg",
    ] {
        assert!(output.join(name).is_file());
    }
    assert!(splice_girl::explain::write_bundle(&output, &r, &m).is_err());
    std::fs::remove_dir_all(output).unwrap();
}
