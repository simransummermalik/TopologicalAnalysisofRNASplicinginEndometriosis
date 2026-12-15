//! CLI entry point for `splice-girl`. The direct command accepts a junction
//! TSV, `gene` compares one gene, `compare` summarizes every observed gene,
//! `report` saves an offline comparison report, `validate` audits inputs, and
//! `--start` opens an interactive menu. ROADMAP.md's
//! `gene` syntax is directory-based (`--case dir/ --control dir/`); this
//! implementation instead takes one junction TSV (already carrying
//! `sample_id`) plus a separate manifest TSV, matching the formats this
//! tool actually parses. `analyze` is also available as an explicit alias
//! for the direct command. `stats` runs an explicitly configured unpaired
//! permutation/BH analysis. Biological eligibility and ranking need review.
use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::io::{self, IsTerminal, Write};
use std::path::Path;
use std::process::ExitCode;

use splice_girl::analyze_junctions;
use splice_girl::audit::{ValidationSummary, summarize_validation};
use splice_girl::compare::{
    ComparisonStatus, GeneComparison, GeneComparisonSummary, compare_all_genes, compare_gene,
};
use splice_girl::manifest::parse_manifest;
use splice_girl::output::{
    ExportSummary, write_analysis_bundle, write_compare_bundle, write_gene_bundle,
    write_report_bundle, write_stats_bundle,
};
use splice_girl::parser::parse_tsv;
use splice_girl::ranking::RankBy;
use splice_girl::statistics::{
    StatsOptions, alternative_name, parse_alternative, parse_gene_family, test_gene_family,
    validate_independent_metadata,
};
use splice_girl::visualize::write_svg;

fn main() -> ExitCode {
    let command: Vec<String> = env::args().collect();
    if command.get(1).is_some_and(|argument| argument == "--start") {
        print_banner();
    }
    match run(&command) {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("error: {error}");
            ExitCode::FAILURE
        }
    }
}

fn print_banner() {
    let banner = include_str!("../assets/splice_girl_banner.txt");
    if io::stdout().is_terminal() {
        print!("\x1b[38;5;217m{banner}\x1b[0m");
    } else {
        print!("{banner}");
    }
    println!();
    let _ = io::stdout().flush();
}

fn usage(program: &str) -> String {
    format!(
        "Splice Girl — turn RNA splice junctions into graphs and Hodge measurements\n\n\
usage:\n  \
  {program} --start\n  \
  {program} <junctions.tsv> [--output <folder>]\n  \
  {program} analyze <junctions.tsv> [--output <folder>]\n  \
  {program} validate <junctions.tsv> [manifest.tsv]\n  \
  {program} gene <GENE_ID> <junctions.tsv> <manifest.tsv> [--output <folder>]\n  \
  {program} compare <junctions.tsv> <manifest.tsv> [--output <folder>]\n  \
  {program} report <junctions.tsv> <manifest.tsv> --output <folder>\n  \
  {program} stats <junctions.tsv> <manifest.tsv> --genes <family.tsv> --family <label> --alternative <two-sided|case-greater|case-less> --design independent --min-per-group <n> --output <folder> [--rank-by <absolute-effect|adjusted-p>]\n  \
  {program} explain <GENE_ID> <shared-junctions.tsv> <manifest.tsv> --output <folder>\n  \
  {program} visualize <SAMPLE_ID> <GENE_ID> <junctions.tsv> <output.svg>\n\n\
  {program} prepare-shared --help\n  \
  {program} sensitivity --help\n  \
  {program} example --output <new-folder>\n\n\
  {program} check --config <analysis.json>\n  \
  {program} run --config <analysis.json>\n  \
  {program} cite\n\n\
commands:\n  \
  analyze     calculate graph and Hodge measurements\n  \
  validate    audit inputs, sample matching, graphs, and math checks\n  \
  gene        compare one gene across case/control samples\n  \
  compare     descriptively compare every observed gene across groups\n  \
  report      save comparison tables, an offline report, and graph figures\n  \
  stats       run explicit-family exact permutation tests and BH correction\n  \
  explain     show which junctions contribute to a group difference\n  \
  visualize   save one sample/gene graph as a browser-ready SVG\n  \
  prepare-shared  prepare common graphs, zeros and eligibility tables\n  \
  sensitivity    run shared-graph scenarios and optional statistics\n  \
  example        write small synthetic inputs for the installed tool\n  \
  check          validate a saved configuration without writing outputs\n  \
  run            run a checked configuration and save a report\n  \
  cite           print software citation metadata\n  \
  --start     open the interactive menu"
    )
}

fn command_help(program: &str, name: &str) -> Option<String> {
    let (syntax, explanation) = match name {
        "analyze" => (
            "analyze <junctions.tsv> [--output <new-folder>]",
            "Calculate Hodge measurements for each sample and gene. With --output, save sample_metrics.tsv, junction_components.tsv and run_manifest.json.\nInput columns: sample_id, gene_id, from, to, count (tab-separated).",
        ),
        "validate" => (
            "validate <junctions.tsv> [manifest.tsv]",
            "Check input formatting, sample IDs, graph structure and numerical identities. Writes no files; exits unsuccessfully if validation fails.\nManifest columns: sample_id and condition (case or control).",
        ),
        "gene" => (
            "gene <GENE_ID> <junctions.tsv> <manifest.tsv> [--output <new-folder>]",
            "Compare one gene's cycle fractions across samples. Use the exact gene_id from the junction table. Results are descriptive; no p-values are calculated.",
        ),
        "compare" => (
            "compare <junctions.tsv> <manifest.tsv> [--output <new-folder>]",
            "Summarize observed genes across case and control samples. Missing measurements remain missing. Results are descriptive; no p-values are calculated.",
        ),
        "report" => (
            "report <junctions.tsv> <manifest.tsv> --output <new-folder>",
            "Save an offline HTML report, result tables and SVG graph figures. Open report.html in a browser after completion; keep the folder together when sharing.\nThe output folder must not already exist.",
        ),
        "explain" => (
            "explain <GENE_ID> <shared-junctions.tsv> <manifest.tsv> --output <new-folder>",
            "Attribute a descriptive case/control cycle-fraction difference to junctions, with counts, sample evidence and decomposition figures. Requires the same directed graph in every manifest sample. Open report.html in the output folder.",
        ),
        "visualize" => (
            "visualize <SAMPLE_ID> <GENE_ID> <junctions.tsv> <output.svg>",
            "Save observed, gradient and cycle panels for one sample and gene. Use IDs from the junction table. Open the SVG in a browser on your own computer; copy it from the HPC first if needed.",
        ),
        "stats" => (
            "stats <junctions.tsv> <manifest.tsv> --genes <family.tsv> --family <label> --alternative <two-sided|case-greater|case-less> --design independent --min-per-group <n> --output <new-folder> [--rank-by <absolute-effect|adjusted-p>]",
            "Run exact label-permutation tests with BH correction for an explicit gene family. Declare the alternative, independent-sample design and minimum group size. For the cohort workflow with shared topology, use run --config <analysis.json>.",
        ),
        "cite" => (
            "cite",
            "Print the supplied CITATION.cff software citation metadata.",
        ),
        _ => return None,
    };
    Some(format!("usage: {program} {syntax}\n\n{explanation}"))
}

fn run(command: &[String]) -> Result<(), String> {
    let program = command
        .first()
        .cloned()
        .unwrap_or_else(|| "splice-girl".to_owned());
    let mut arguments = command.iter().skip(1).cloned();
    let first_argument = arguments.next().ok_or_else(|| usage(&program))?;

    if matches!(first_argument.as_str(), "--help" | "-h" | "help") {
        println!("{}", usage(&program));
        return Ok(());
    }

    if matches!(first_argument.as_str(), "--version" | "-V") {
        println!("splice-girl {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }

    if command.len() == 3 && matches!(command[2].as_str(), "--help" | "-h") {
        if let Some(help) = command_help(&program, &first_argument) {
            println!("{help}");
            return Ok(());
        }
    }

    if first_argument == "--start" {
        if arguments.next().is_some() {
            return Err(usage(&program));
        }
        return run_start_menu();
    }

    if first_argument == "explain" {
        return splice_girl::explain::run_command(&arguments.collect::<Vec<_>>());
    }

    if first_argument == "stats" {
        return run_stats_command(arguments.collect(), command);
    }

    if matches!(first_argument.as_str(), "check" | "run") {
        return splice_girl::shared::run_config_command(
            &first_argument,
            &arguments.collect::<Vec<_>>(),
            command,
        );
    }
    if first_argument == "cite" {
        if arguments.next().is_some() {
            return Err("usage: splice-girl cite".to_owned());
        }
        print!("{}", include_str!("../CITATION.cff"));
        return Ok(());
    }

    if matches!(
        first_argument.as_str(),
        "prepare-shared" | "sensitivity" | "example"
    ) {
        return splice_girl::shared::run_command(
            &first_argument,
            &arguments.collect::<Vec<_>>(),
            command,
        );
    }

    if first_argument == "gene" {
        let gene_id = arguments.next().ok_or_else(|| usage(&program))?;
        if gene_id.trim().is_empty() {
            return Err(
                "gene ID cannot be empty; provide the gene_id used in the junction TSV".to_owned(),
            );
        }
        let junctions_path = arguments.next().ok_or_else(|| usage(&program))?;
        let manifest_path = arguments.next().ok_or_else(|| usage(&program))?;
        let output_dir = parse_optional_output(arguments.collect(), &program)?;
        let (results, comparison) = run_gene_comparison(
            &gene_id,
            Path::new(&junctions_path),
            Path::new(&manifest_path),
        )?;
        if let Some(output_dir) = output_dir {
            let summary = write_gene_bundle(
                &output_dir,
                Path::new(&junctions_path),
                Path::new(&manifest_path),
                &results,
                &comparison,
                command,
            )?;
            print_export_summary(&summary);
        }
        return print_gene_comparison(&comparison);
    }

    if first_argument == "validate" {
        let junctions_path = arguments.next().ok_or_else(|| usage(&program))?;
        let remaining: Vec<String> = arguments.collect();
        let manifest_path = match remaining.as_slice() {
            [] => None,
            [path] => Some(path.as_str()),
            _ => return Err(usage(&program)),
        };
        let summary = validate_paths(Path::new(&junctions_path), manifest_path.map(Path::new))?;
        return print_validation_summary(&summary);
    }

    if matches!(first_argument.as_str(), "compare" | "report") {
        let junctions_path = arguments.next().ok_or_else(|| usage(&program))?;
        let manifest_path = arguments.next().ok_or_else(|| usage(&program))?;
        let output_dir = parse_optional_output(arguments.collect(), &program)?;
        if first_argument == "report" && output_dir.is_none() {
            return Err("report needs --output <new-folder>; open report.html inside that folder after the command finishes".to_owned());
        }
        let (results, summaries) =
            run_all_gene_comparisons(Path::new(&junctions_path), Path::new(&manifest_path))?;
        if let Some(output_dir) = output_dir {
            let writer = if first_argument == "report" {
                write_report_bundle
            } else {
                write_compare_bundle
            };
            let summary = writer(
                &output_dir,
                Path::new(&junctions_path),
                Path::new(&manifest_path),
                &results,
                &summaries,
                command,
            )?;
            print_export_summary(&summary);
            if first_argument == "report" {
                println!(
                    "Open in your browser: {}",
                    output_dir.join("report.html").display()
                );
            }
        }
        return print_all_gene_comparisons(&summaries);
    }

    if first_argument == "visualize" {
        let sample_id = arguments.next().ok_or_else(|| usage(&program))?;
        let gene_id = arguments.next().ok_or_else(|| usage(&program))?;
        if sample_id.trim().is_empty() || gene_id.trim().is_empty() {
            return Err(
                "sample ID and gene ID cannot be empty; use values present in the junction TSV"
                    .to_owned(),
            );
        }
        let junctions_path = arguments.next().ok_or_else(|| usage(&program))?;
        let output_path = arguments.next().ok_or_else(|| usage(&program))?;
        if arguments.next().is_some() {
            return Err(usage(&program));
        }
        return create_visualization(
            &sample_id,
            &gene_id,
            Path::new(&junctions_path),
            Path::new(&output_path),
        );
    }

    if first_argument == "analyze" {
        let junctions_path = arguments.next().ok_or_else(|| usage(&program))?;
        let output_dir = parse_optional_output(arguments.collect(), &program)?;
        let results = analyze_path(Path::new(&junctions_path))?;
        if let Some(output_dir) = output_dir {
            let summary =
                write_analysis_bundle(&output_dir, Path::new(&junctions_path), &results, command)?;
            print_export_summary(&summary);
        }
        return print_results(&results);
    }

    let output_dir = parse_optional_output(arguments.collect(), &program)?;

    let results = analyze_path(Path::new(&first_argument))?;
    if let Some(output_dir) = output_dir {
        let summary =
            write_analysis_bundle(&output_dir, Path::new(&first_argument), &results, command)?;
        print_export_summary(&summary);
    }
    print_results(&results)
}

fn run_stats_command(arguments: Vec<String>, command: &[String]) -> Result<(), String> {
    if arguments.as_slice() == ["--help"] {
        println!("{}", usage("splice-girl"));
        return Ok(());
    }
    let [junctions_path, manifest_path, rest @ ..] = arguments.as_slice() else {
        return Err(usage("splice-girl"));
    };
    if rest.len() % 2 != 0 {
        return Err("each stats option needs a value; use splice-girl stats --help".to_owned());
    }
    let mut flags = BTreeMap::new();
    for pair in rest.chunks_exact(2) {
        if !matches!(
            pair[0].as_str(),
            "--genes"
                | "--family"
                | "--alternative"
                | "--design"
                | "--min-per-group"
                | "--output"
                | "--rank-by"
        ) {
            return Err(format!(
                "unknown stats option '{}'; use splice-girl stats --help",
                pair[0]
            ));
        }
        if pair[1].trim().is_empty() {
            return Err(format!("{} needs a nonempty value", pair[0]));
        }
        if flags.insert(pair[0].as_str(), pair[1].as_str()).is_some() {
            return Err(format!("duplicate stats option '{}'", pair[0]));
        }
    }
    let required = |name: &str| {
        flags.get(name).copied().ok_or_else(|| format!("stats requires {name}; choose the gene family, alternative, design, replication threshold, and output explicitly"))
    };
    let gene_path = Path::new(required("--genes")?);
    let family_id = required("--family")?.to_owned();
    let alternative = parse_alternative(required("--alternative")?)?;
    if required("--design")? != "independent" {
        return Err("stats supports only --design independent; paired, repeated-subject, or blocked designs require a different permutation procedure".to_owned());
    }
    let min_per_group = required("--min-per-group")?
        .parse::<usize>()
        .map_err(|_| "--min-per-group must be an integer of at least 2".to_owned())?;
    if min_per_group < 2 {
        return Err(
            "--min-per-group must be at least 2; one sample per group is descriptive only"
                .to_owned(),
        );
    }
    let output_dir = Path::new(required("--output")?);
    let gene_ids = parse_gene_family(gene_path)?;
    let annotations = splice_girl::annotations::read_annotations(gene_path)?;
    let selected: BTreeSet<&str> = gene_ids.iter().map(String::as_str).collect();
    let manifest = parse_manifest(Path::new(manifest_path))?;
    validate_independent_metadata(Path::new(manifest_path))?;
    let junctions = parse_tsv(Path::new(junctions_path))?;
    let results = analyze_junctions(
        junctions
            .into_iter()
            .filter(|row| selected.contains(row.gene_id.as_str()))
            .collect(),
    )?;
    let mut statistics = test_gene_family(
        &manifest,
        &results,
        &gene_ids,
        StatsOptions {
            family_id,
            alternative,
            min_per_group,
            rank_by: flags
                .get("--rank-by")
                .map(|value| RankBy::parse(value))
                .transpose()?,
        },
    )?;
    statistics.annotations = annotations;
    let saved = write_stats_bundle(
        output_dir,
        Path::new(junctions_path),
        Path::new(manifest_path),
        gene_path,
        &results,
        &statistics,
        command,
    )?;
    print_export_summary(&saved);
    println!(
        "statistics: exact independent-sample permutations; alternative={}; family={}; tested={}; untested={}",
        alternative_name(alternative),
        statistics.family.family_id,
        statistics.family.tested_count,
        statistics.family.untested_count
    );
    println!(
        "gene_id\tstatus\teffect_case_minus_control\tp_value\tadjusted_p_value\tuntested_reason"
    );
    for (row, summary) in statistics.genes.iter().zip(&statistics.comparisons) {
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}",
            row.gene_id,
            row.status,
            terminal_number(summary.mean_difference),
            terminal_number(row.permutation.as_ref().map(|test| test.p_value)),
            terminal_number(row.adjusted_p_value),
            row.reason
        );
    }
    let set = &statistics.set_test;
    match &set.permutation {
        Some(test) => println!(
            "gene-set test: genes_used={}; left_out={}; {}={}; signed_effect_case_minus_control={}; p_value={}",
            set.genes_used,
            set.genes_left_out,
            splice_girl::statistics::set_statistic_name(statistics.options.alternative),
            terminal_number(Some(test.observed_effect)),
            terminal_number(set.signed_effect),
            terminal_number(Some(test.p_value))
        ),
        None => println!("gene-set test: untested ({})", set.reason),
    }
    println!(
        "Open in your browser: {}",
        output_dir.join("report.html").display()
    );
    if statistics.family.tested_count == 0 {
        return Err("no requested gene was testable; diagnostic results were saved; review statistics.tsv and comparisons.tsv".to_owned());
    }
    Ok(())
}

fn parse_optional_output(
    arguments: Vec<String>,
    program: &str,
) -> Result<Option<std::path::PathBuf>, String> {
    match arguments.as_slice() {
        [] => Ok(None),
        [flag, folder]
            if matches!(flag.as_str(), "--output" | "-o") && !folder.trim().is_empty() =>
        {
            Ok(Some(folder.into()))
        }
        _ => Err(usage(program)),
    }
}

fn analyze_path(path: &Path) -> Result<Vec<splice_girl::GroupResult>, String> {
    let junctions = parse_tsv(path)?;
    analyze_junctions(junctions).map_err(|error| {
        format!(
            "analysis of junction TSV {} failed: {error}",
            path.display()
        )
    })
}

fn run_gene_comparison(
    gene_id: &str,
    junctions_path: &Path,
    manifest_path: &Path,
) -> Result<(Vec<splice_girl::GroupResult>, GeneComparison), String> {
    let manifest = parse_manifest(manifest_path)?;
    let results = analyze_path(junctions_path)?;
    let comparison = compare_gene(&manifest, &results, gene_id);
    Ok((results, comparison))
}

fn run_all_gene_comparisons(
    junctions_path: &Path,
    manifest_path: &Path,
) -> Result<(Vec<splice_girl::GroupResult>, Vec<GeneComparisonSummary>), String> {
    let manifest = parse_manifest(manifest_path)?;
    let results = analyze_path(junctions_path)?;
    let summaries = compare_all_genes(&manifest, &results);
    Ok((results, summaries))
}

fn validate_paths(
    junctions_path: &Path,
    manifest_path: Option<&Path>,
) -> Result<ValidationSummary, String> {
    let junctions = parse_tsv(junctions_path)?;
    let results = analyze_junctions(junctions.clone()).map_err(|error| {
        format!(
            "analysis of junction TSV {} failed during validation: {error}",
            junctions_path.display()
        )
    })?;
    let manifest = manifest_path.map(parse_manifest).transpose()?;
    Ok(summarize_validation(
        &junctions,
        &results,
        manifest.as_deref(),
    ))
}

fn run_start_menu() -> Result<(), String> {
    loop {
        println!();
        println!("  Splice Girl");
        println!("  -----------");
        println!("  [1] Analyze a junction TSV");
        println!("  [2] Compare one gene across case/control samples");
        println!("  [3] Save one splice graph as an SVG");
        println!("  [4] Validate inputs and mathematical checks");
        println!("  [5] Compare every observed gene");
        println!("  [6] Save a comparison report and graph figures");
        println!("  [7] Run exact statistical tests and save a report");
        println!("  [q] Quit");
        println!();

        let Some(choice) = prompt("  Choose an option: ")? else {
            return Ok(());
        };

        match choice.trim().to_ascii_lowercase().as_str() {
            "1" => {
                let Some(path) = prompt("  Junction TSV path: ")? else {
                    return Ok(());
                };
                let path = path.trim();
                if path.is_empty() {
                    println!("  Please enter a TSV path.");
                    continue;
                }

                let output_dir = prompt("  Output folder (leave blank for terminal only): ")?;
                let output_dir = output_dir
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(std::path::PathBuf::from);
                let menu_command = vec!["splice-girl".to_owned(), "--start".to_owned()];
                let outcome = analyze_path(Path::new(path)).and_then(|results| {
                    if let Some(output_dir) = &output_dir {
                        let summary = write_analysis_bundle(
                            output_dir,
                            Path::new(path),
                            &results,
                            &menu_command,
                        )?;
                        print_export_summary(&summary);
                    }
                    print_results(&results)
                });
                match outcome {
                    Ok(()) => {
                        if prompt("  Press Enter to return to the menu...")?.is_none() {
                            return Ok(());
                        }
                    }
                    Err(error) => println!("  error: {error}"),
                }
            }
            "2" => {
                let Some(gene_id) = prompt("  Gene ID: ")? else {
                    return Ok(());
                };
                let Some(junctions_path) = prompt("  Junction TSV path: ")? else {
                    return Ok(());
                };
                let Some(manifest_path) = prompt("  Sample manifest TSV path: ")? else {
                    return Ok(());
                };
                let gene_id = gene_id.trim();
                let junctions_path = junctions_path.trim();
                let manifest_path = manifest_path.trim();
                if gene_id.is_empty() || junctions_path.is_empty() || manifest_path.is_empty() {
                    println!("  Please enter a gene ID and both file paths.");
                    continue;
                }

                let output_dir = prompt("  Output folder (leave blank for terminal only): ")?;
                let output_dir = output_dir
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(std::path::PathBuf::from);
                let menu_command = vec!["splice-girl".to_owned(), "--start".to_owned()];
                let outcome = run_gene_comparison(
                    gene_id,
                    Path::new(junctions_path),
                    Path::new(manifest_path),
                )
                .and_then(|(results, comparison)| {
                    if let Some(output_dir) = &output_dir {
                        let summary = write_gene_bundle(
                            output_dir,
                            Path::new(junctions_path),
                            Path::new(manifest_path),
                            &results,
                            &comparison,
                            &menu_command,
                        )?;
                        print_export_summary(&summary);
                    }
                    print_gene_comparison(&comparison)
                });
                match outcome {
                    Ok(()) => {
                        if prompt("  Press Enter to return to the menu...")?.is_none() {
                            return Ok(());
                        }
                    }
                    Err(error) => println!("  error: {error}"),
                }
            }
            "3" => {
                let Some(sample_id) = prompt("  Sample ID: ")? else {
                    return Ok(());
                };
                let Some(gene_id) = prompt("  Gene ID: ")? else {
                    return Ok(());
                };
                let Some(junctions_path) = prompt("  Junction TSV path: ")? else {
                    return Ok(());
                };
                let Some(output_path) = prompt("  Output SVG path: ")? else {
                    return Ok(());
                };
                let sample_id = sample_id.trim();
                let gene_id = gene_id.trim();
                let junctions_path = junctions_path.trim();
                let output_path = output_path.trim();
                if sample_id.is_empty()
                    || gene_id.is_empty()
                    || junctions_path.is_empty()
                    || output_path.is_empty()
                {
                    println!("  Please enter a sample ID, gene ID, and both file paths.");
                    continue;
                }

                match create_visualization(
                    sample_id,
                    gene_id,
                    Path::new(junctions_path),
                    Path::new(output_path),
                ) {
                    Ok(()) => {
                        if prompt("  Press Enter to return to the menu...")?.is_none() {
                            return Ok(());
                        }
                    }
                    Err(error) => println!("  error: {error}"),
                }
            }
            "4" => {
                let Some(junctions_path) = prompt("  Junction TSV path: ")? else {
                    return Ok(());
                };
                let manifest_path = prompt("  Sample manifest path (optional): ")?;
                let junctions_path = junctions_path.trim();
                let manifest_path = manifest_path
                    .as_deref()
                    .map(str::trim)
                    .filter(|p| !p.is_empty());
                if junctions_path.is_empty() {
                    println!("  Please enter a junction TSV path.");
                    continue;
                }

                let outcome =
                    validate_paths(Path::new(junctions_path), manifest_path.map(Path::new))
                        .and_then(|summary| print_validation_summary(&summary));
                match outcome {
                    Ok(()) => {
                        if prompt("  Press Enter to return to the menu...")?.is_none() {
                            return Ok(());
                        }
                    }
                    Err(error) => println!("  error: {error}"),
                }
            }
            "5" | "6" => {
                let with_report = choice.trim() == "6";
                let Some(junctions_path) = prompt("  Junction TSV path: ")? else {
                    return Ok(());
                };
                let Some(manifest_path) = prompt("  Sample manifest TSV path: ")? else {
                    return Ok(());
                };
                let junctions_path = junctions_path.trim();
                let manifest_path = manifest_path.trim();
                if junctions_path.is_empty() || manifest_path.is_empty() {
                    println!("  Please enter both file paths.");
                    continue;
                }

                let output_dir = prompt(if with_report {
                    "  New report folder: "
                } else {
                    "  Output folder (leave blank for terminal only): "
                })?;
                let output_dir = output_dir
                    .as_deref()
                    .map(str::trim)
                    .filter(|value| !value.is_empty())
                    .map(std::path::PathBuf::from);
                if with_report && output_dir.is_none() {
                    println!("  Please enter a new folder for the report.");
                    continue;
                }
                let menu_command = vec!["splice-girl".to_owned(), "--start".to_owned()];
                let outcome =
                    run_all_gene_comparisons(Path::new(junctions_path), Path::new(manifest_path))
                        .and_then(|(results, summaries)| {
                            if let Some(output_dir) = &output_dir {
                                let writer = if with_report {
                                    write_report_bundle
                                } else {
                                    write_compare_bundle
                                };
                                let summary = writer(
                                    output_dir,
                                    Path::new(junctions_path),
                                    Path::new(manifest_path),
                                    &results,
                                    &summaries,
                                    &menu_command,
                                )?;
                                print_export_summary(&summary);
                                if with_report {
                                    println!(
                                        "  Open in your browser: {}",
                                        output_dir.join("report.html").display()
                                    );
                                }
                            }
                            print_all_gene_comparisons(&summaries)
                        });
                match outcome {
                    Ok(()) => {
                        if prompt("  Press Enter to return to the menu...")?.is_none() {
                            return Ok(());
                        }
                    }
                    Err(error) => println!("  error: {error}"),
                }
            }
            "7" => {
                let prompts = [
                    ("", "  Junction TSV path: "),
                    ("", "  Sample manifest TSV path: "),
                    ("--genes", "  Gene family TSV path: "),
                    ("--family", "  Family label: "),
                    (
                        "--alternative",
                        "  Alternative (two-sided / case-greater / case-less): ",
                    ),
                    (
                        "--design",
                        "  Design (enter independent only for independent, unpaired subjects): ",
                    ),
                    (
                        "--min-per-group",
                        "  Minimum eligible samples per group (at least 2): ",
                    ),
                    ("--output", "  New statistics output folder: "),
                ];
                let mut arguments = Vec::new();
                for (flag, question) in prompts {
                    let Some(value) = prompt(question)? else {
                        return Ok(());
                    };
                    if !flag.is_empty() {
                        arguments.push(flag.to_owned());
                    }
                    arguments.push(value.trim().to_owned());
                }
                let mut command = vec!["splice-girl".to_owned(), "stats".to_owned()];
                command.extend(arguments.clone());
                if let Err(error) = run_stats_command(arguments, &command) {
                    println!("  error: {error}");
                }
                if prompt("  Press Enter to return to the menu...")?.is_none() {
                    return Ok(());
                }
            }
            "q" => return Ok(()),
            "" => {}
            _ => println!("  Please choose 1, 2, 3, 4, 5, 6, 7, or q."),
        }
    }
}

fn create_visualization(
    sample_id: &str,
    gene_id: &str,
    junctions_path: &Path,
    output_path: &Path,
) -> Result<(), String> {
    let results = analyze_path(junctions_path)?;
    let available: Vec<String> = results
        .iter()
        .map(|result| format!("{}/{}", result.sample_id, result.gene_id))
        .collect();
    let result = results
        .iter()
        .find(|result| result.sample_id == sample_id && result.gene_id == gene_id)
        .ok_or_else(|| {
            format!(
                "no graph found for sample '{sample_id}' and gene '{gene_id}'; available sample/gene pairs: {}",
                available.join(", ")
            )
        })?;

    if !result.decomposition.checks.passed {
        return Err(format!(
            "refusing to visualize sample '{sample_id}' and gene '{gene_id}' because its mathematical checks failed"
        ));
    }

    write_svg(output_path, result)?;
    println!("graph saved: {}", output_path.display());
    println!("open the SVG in a web browser to view it");
    Ok(())
}

fn prompt(message: &str) -> Result<Option<String>, String> {
    print!("{message}");
    io::stdout()
        .flush()
        .map_err(|error| format!("could not flush terminal prompt: {error}"))?;
    let mut line = String::new();
    let bytes_read = io::stdin()
        .read_line(&mut line)
        .map_err(|error| format!("could not read terminal input: {error}"))?;
    if bytes_read == 0 {
        Ok(None)
    } else {
        Ok(Some(line))
    }
}

fn print_results(results: &[splice_girl::GroupResult]) -> Result<(), String> {
    // Keep the terminal readable for large runs. Per-gene metrics and
    // per-junction components are already available in the TSV bundle.
    let samples: BTreeSet<&str> = results
        .iter()
        .map(|result| result.sample_id.as_str())
        .collect();
    let junctions: usize = results.iter().map(|result| result.graph.edges.len()).sum();
    let passed = results
        .iter()
        .filter(|result| result.decomposition.checks.passed)
        .count();
    let failed = results.len() - passed;
    let cycle_signal = results
        .iter()
        .filter(|result| result.decomposition.cycle_fraction > 1e-8)
        .count();

    println!("Analysis complete");
    println!("  samples: {}", samples.len());
    println!("  sample/gene graphs: {}", results.len());
    println!("  splice junctions: {junctions}");
    println!("  math checks: {passed} passed, {failed} failed");
    println!("  graphs with measurable cycle fraction (>1e-8): {cycle_signal}");

    if let Some(failure) = results
        .iter()
        .find(|result| !result.decomposition.checks.passed)
    {
        return Err(format!(
            "mathematical checks failed for sample {} and gene {}",
            failure.sample_id, failure.gene_id
        ));
    }

    Ok(())
}

fn print_gene_comparison(comparison: &GeneComparison) -> Result<(), String> {
    println!("gene: {}", comparison.gene_id);
    println!(
        "included: {} sample(s), excluded: {} sample(s)",
        comparison.included.len(),
        comparison.excluded.len()
    );

    if !comparison.included.is_empty() {
        println!();
        println!("included:");
        println!("  sample_id\tcondition\tcycle_fraction");
        for sample in &comparison.included {
            println!(
                "  {}\t{}\t{:.10}",
                sample.sample_id, sample.condition, sample.cycle_fraction
            );
        }
    }

    if !comparison.excluded.is_empty() {
        println!();
        println!("excluded:");
        println!("  sample_id\treason");
        for sample in &comparison.excluded {
            println!("  {}\t{}", sample.sample_id, sample.reason);
        }
    }
    println!();

    if comparison.included.is_empty() {
        return Err(format!(
            "no eligible samples for gene {}: every sample was excluded; check that junction sample_id values match the manifest and that this gene has junction rows",
            comparison.gene_id
        ));
    }

    let case_count = comparison
        .included
        .iter()
        .filter(|sample| sample.condition == splice_girl::manifest::Condition::Case)
        .count();
    let control_count = comparison.included.len() - case_count;
    if case_count == 0 || control_count == 0 {
        let missing_group = if case_count == 0 { "case" } else { "control" };
        return Err(format!(
            "cannot compare gene {}: no eligible {missing_group} samples remain; add a matching {missing_group} sample or review the exclusions above",
            comparison.gene_id
        ));
    }

    Ok(())
}

fn print_validation_summary(summary: &ValidationSummary) -> Result<(), String> {
    println!("validation summary");
    println!("  junction_rows: {}", summary.junction_rows);
    println!("  samples: {}", summary.samples);
    println!("  genes: {}", summary.genes);
    println!("  sample_gene_groups: {}", summary.sample_gene_groups);
    println!("  total_read_support: {:.10}", summary.total_read_support);
    println!(
        "  group_support_range: {:.10} to {:.10}",
        summary.minimum_group_support, summary.maximum_group_support
    );
    println!("  mathematical_checks_passed: {}", summary.checks_passed);
    println!("  mathematical_checks_failed: {}", summary.checks_failed);

    if let Some(manifest) = &summary.manifest {
        println!("manifest summary");
        println!("  manifest_samples: {}", manifest.manifest_samples);
        println!("  case_samples: {}", manifest.case_samples);
        println!("  control_samples: {}", manifest.control_samples);
        println!(
            "  junction_samples_without_metadata: {}",
            display_list(&manifest.junction_samples_without_metadata)
        );
        println!(
            "  manifest_samples_without_junctions: {}",
            display_list(&manifest.manifest_samples_without_junctions)
        );
    }

    let math_failed = summary.checks_failed > 0;
    let manifest_failed = summary.manifest.as_ref().is_some_and(|manifest| {
        manifest.case_samples == 0
            || manifest.control_samples == 0
            || !manifest.junction_samples_without_metadata.is_empty()
            || !manifest.manifest_samples_without_junctions.is_empty()
    });
    if math_failed || manifest_failed {
        println!("validation_status: FAIL");
        return Err(
            "validation found failed mathematical checks or sample/manifest mismatches; review the named counts and sample IDs above"
                .to_owned(),
        );
    }

    println!("validation_status: PASS");
    println!();
    Ok(())
}

fn print_all_gene_comparisons(summaries: &[GeneComparisonSummary]) -> Result<(), String> {
    println!("all-gene descriptive comparison");
    println!(
        "gene_id\tstatus\tcase_n\tcontrol_n\tcase_mean\tcontrol_mean\tmean_difference_case_minus_control\tcase_median\tcontrol_median\tcase_range\tcontrol_range\texcluded"
    );
    for summary in summaries {
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            summary.comparison.gene_id,
            summary.status,
            summary.case.as_ref().map_or(0, |group| group.n),
            summary.control.as_ref().map_or(0, |group| group.n),
            terminal_number(summary.case.as_ref().map(|group| group.mean)),
            terminal_number(summary.control.as_ref().map(|group| group.mean)),
            terminal_number(summary.mean_difference),
            terminal_number(summary.case.as_ref().map(|group| group.median)),
            terminal_number(summary.control.as_ref().map(|group| group.median)),
            terminal_range(summary.case.as_ref()),
            terminal_range(summary.control.as_ref()),
            summary.comparison.excluded.len(),
        );
    }

    let complete = summaries
        .iter()
        .filter(|summary| summary.status == ComparisonStatus::Complete)
        .count();
    println!();
    println!("genes_total: {}", summaries.len());
    println!("genes_with_both_groups: {complete}");
    println!("effect_definition: case mean minus control mean");
    println!("inference: descriptive only; no p-values, q-values, or ranking calculated");
    println!();

    if complete == 0 {
        return Err(
            "no gene has at least one eligible case and one eligible control sample; review each gene status and the sample manifest"
                .to_owned(),
        );
    }
    Ok(())
}

fn terminal_number(value: Option<f64>) -> String {
    value
        .map(|number| format!("{number:.10}"))
        .unwrap_or_else(|| "NA".to_owned())
}

fn terminal_range(group: Option<&splice_girl::compare::ConditionSummary>) -> String {
    group
        .map(|group| format!("{:.10}..{:.10}", group.minimum, group.maximum))
        .unwrap_or_else(|| "NA".to_owned())
}

fn display_list(values: &[String]) -> String {
    if values.is_empty() {
        "none".to_owned()
    } else {
        values.join(", ")
    }
}

fn print_export_summary(summary: &ExportSummary) {
    println!("results saved: {}", summary.output_dir.display());
    println!("run_id: {}", summary.run_id);
    for file in &summary.files {
        println!("  {}", file.display());
    }
    println!();
}
