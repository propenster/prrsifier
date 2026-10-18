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

    /// Root dir containing data/prrsv1 and data/prrsv2 directories
    /// /// Defaults to the bundled reference set inside the Docker image.
    /// Can also be set via the PRRSIFIER_DATA environment variable.
    #[arg(short, long, env = "PRRSIFIER_DATA", default_value = "data")]
    data_dir: PathBuf,

    /// Confidence Threshold below which queryies are classified as "Unclassified" "Novel"
    #[arg(short, long, default_value_t = 0.10)]
    min_confidence: f64,

    /// Maximum patristic distance to nearest reference before flagging as Novel/Divergent
    #[arg(long, default_value_t = 0.075)]
    pub max_distance: f64,

    /// Keep intermediate files (e.g. BLAST results) for debugging (default: temp)
    #[arg(long, default_value = "temp")]
    workdir: Option<PathBuf>,

    /// Number of threads to use for classification
    #[arg(short, long, default_value_t = 1)]
    threads: usize,
}

fn main() -> Result<()> {
    let cli = Cli::parse();
    println!("Input: {}", cli.input.display());
    println!("Output: {}", cli.output.display());
    println!("Data Directory: {}", cli.data_dir.display());
    println!("Minimum Confidence: {}", cli.min_confidence);
    println!("Work Directory: {:?}", cli.workdir);
    println!("Threads: {}", cli.threads);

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
