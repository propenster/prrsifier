mod blast;
mod classify;
mod distance;
mod io;
mod newick;
use std::path::PathBuf;

use anyhow::{Context, Result};
use clap::Parser;

#[derive(Debug, Parser)]
#[command(
    name = "prrsifier",
    version,
    about = "PRRSV ORF5 Evolutionary Lineage and Genetic Clade Classifier",
    author = "Faith (propenster) Olusegun"
)]
struct Cli {
    /// Path to the Input FASTA of query ORF5 sequences
    #[arg(short, long)]
    input: PathBuf,

    /// Output TSV file with the classification results
    #[arg(short, long, default_value = "output.tsv")]
    output: PathBuf,

    /// Root dir containing prrsv1/ and prrsv2/ reference directories.
    /// Defaults to the bundled reference set inside the Docker image.
    /// Can also be set via the PRRSIFIER_DATA environment variable.
    #[arg(short, long, env = "PRRSIFIER_DATA", default_value = "data")]
    data_dir: PathBuf,

    /// Relative lineage margin threshold below which queries are flagged as Ambiguous/Boundary
    #[arg(short, long, default_value_t = 0.10)]
    min_confidence: f64,

    /// Maximum patristic distance to nearest reference before flagging as Novel/Divergent
    #[arg(long, default_value_t = 0.075)]
    pub max_distance: f64,

    /// Keep intermediate files (alignment, tree) in this directory for debugging
    #[arg(long)]
    workdir: Option<PathBuf>,

    /// Number of threads to use for BLAST and MAFFT
    #[arg(short, long, default_value_t = 1)]
    threads: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    eprintln!("[prrsifier] Input: {}", cli.input.display());
    eprintln!("[prrsifier] Output: {}", cli.output.display());
    eprintln!("[prrsifier] Data Directory: {}", cli.data_dir.display());
    eprintln!(
        "[prrsifier] Thresholds: max_distance={}, min_confidence={}",
        cli.max_distance, cli.min_confidence
    );
    eprintln!("[prrsifier] Threads: {}", cli.threads);

    let queries = io::read_fasta(&cli.input)
        .with_context(|| format!("reading queries from {}", cli.input.display()))?;
    eprintln!("[prrsifier] loaded {} query sequences", queries.len());

    // 2. BLASTn queries vs PRRSV1 and PRRSV2 reference databases
    let species_map = blast::classify_species(&queries, &cli.data_dir, cli.threads)?;
    eprintln!(
        "[prrsifier] species assignment: PRRSV-1: {}, PRRSV-2: {}",
        species_map.prrsv1.len(),
        species_map.prrsv2.len()
    );
    if !species_map.unassigned.is_empty() {
        eprintln!(
            "[prrsifier] warning: {} sequences could not be assigned to PRRSV-1 or PRRSV-2",
            species_map.unassigned.len()
        );
    }
    // 3. For each species: align, build tree, classify
    let mut all_results = Vec::new();
    for species in ["prrsv1", "prrsv2"] {
        let queries = match species {
            "prrsv1" => &species_map.prrsv1,
            _ => &species_map.prrsv2,
        };
        if queries.is_empty() {
            continue;
        }

        let results = classify::run_species(&cli, species, queries)?;
        all_results.extend(results);
    }

    // 4. Write output
    io::write_results(&cli.output, &all_results)?;
    eprintln!(
        "[prrsifier] wrote {} results to {}",
        all_results.len(),
        cli.output.display()
    );
    Ok(())
}
