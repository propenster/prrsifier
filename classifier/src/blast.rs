use anyhow::{Context, Result, bail};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;
use std::process::Command;
use tempfile::NamedTempFile;

use crate::io::FastaRecord;

pub struct SpeciesAssignment {
    pub prrsv1: Vec<FastaRecord>,
    pub prrsv2: Vec<FastaRecord>,
}

/// Classifies input queries into PRRSV-1 or PRRSV-2 by running BLASTn against both reference databases.
pub fn classify_species(
    queries: &[FastaRecord],
    data_dir: &Path,
    threads: usize,
) -> Result<SpeciesAssignment> {
    if queries.is_empty() {
        return Ok(SpeciesAssignment {
            prrsv1: Vec::new(),
            prrsv2: Vec::new(),
        });
    }

    // 1. Write all queries to a single temporary FASTA file for batching
    let mut temp_query_file = NamedTempFile::new().context("Failed to create temp query file")?;
    for q in queries {
        writeln!(temp_query_file, ">{}\n{}", q.id, q.seq)
            .context("Failed to write query sequence to temp file")?;
    }
    temp_query_file
        .flush()
        .context("Failed to flush temp query file")?;
    let query_path = temp_query_file.path();

    // 2. Derive database paths (e.g., data/prrsv1/reference_db and data/prrsv2/reference_db)
    let db1_path = data_dir.join("prrsv1").join("reference_db");
    let db2_path = data_dir.join("prrsv2").join("reference_db");

    // 3. Execute BLASTn against PRRSV1 and PRRSV2 databases
    let top_scores_v1 = run_blastn_batch(query_path, &db1_path, threads)?;
    let top_scores_v2 = run_blastn_batch(query_path, &db2_path, threads)?;

    // 4. Compare bitscores per query and assign species
    let mut v1 = Vec::new();
    let mut v2 = Vec::new();

    for q in queries {
        let score_v1 = top_scores_v1.get(&q.id).copied().unwrap_or(0.0);
        let score_v2 = top_scores_v2.get(&q.id).copied().unwrap_or(0.0);

        if score_v1 == 0.0 && score_v2 == 0.0 {
            eprintln!(
                "[prrsifier] warning: {} produced no BLAST hits against either database",
                q.id
            );
        } else if score_v1 > score_v2 {
            v1.push(q.clone());
        } else {
            // Defaults to PRRSV-2 if score_v2 >= score_v1 > 0
            v2.push(q.clone());
        }
    }

    Ok(SpeciesAssignment {
        prrsv1: v1,
        prrsv2: v2,
    })
}

/// Helper function to execute `blastn` on a batch FASTA file and parse top bitscore per query ID.
fn run_blastn_batch(
    query_path: &Path,
    db_path: &Path,
    threads: usize,
) -> Result<HashMap<String, f64>> {
    // Check if the database files exist before trying to invoke BLAST
    let db_check = format!("{}.nhr", db_path.display());
    if !Path::new(&db_check).exists() && !db_path.exists() {
        bail!(
            "BLAST database file not found at prefix: {}",
            db_path.display()
        );
    }

    let output = Command::new("blastn")
        .arg("-query")
        .arg(query_path)
        .arg("-db")
        .arg(db_path)
        .arg("-outfmt")
        .arg("6 qseqid bitscore")
        .arg("-max_target_seqs")
        .arg("10")
        .arg("-num_threads")
        .arg(threads.to_string())
        .output()
        .context("Failed to execute `blastn`. Ensure BLAST+ tools are installed and in PATH.")?;

    if !output.status.success() {
        let stderr = String::from_utf8_lossy(&output.stderr);
        bail!("blastn failed for DB {}: {}", db_path.display(), stderr);
    }

    let stdout = String::from_utf8_lossy(&output.stdout);
    let mut top_scores: HashMap<String, f64> = HashMap::new();

    for line in stdout.lines() {
        let mut parts = line.split('\t');
        if let (Some(qseqid), Some(score_str)) = (parts.next(), parts.next()) {
            if let Ok(score) = score_str.parse::<f64>() {
                // Keep the highest bitscore seen for each query
                top_scores
                    .entry(qseqid.to_string())
                    .and_modify(|existing| {
                        if score > *existing {
                            *existing = score;
                        }
                    })
                    .or_insert(score);
            }
        }
    }

    Ok(top_scores)
}
