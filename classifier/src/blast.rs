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
    pub unassigned: Vec<FastaRecord>,
}

pub fn classify_species(
    queries: &[FastaRecord],
    data_dir: &Path,
    threads: usize,
) -> Result<SpeciesAssignment> {
    if queries.is_empty() {
        return Ok(SpeciesAssignment {
            prrsv1: Vec::new(),
            prrsv2: Vec::new(),
            unassigned: Vec::new(),
        });
    }

    let mut temp_query_file = NamedTempFile::new().context("Failed to create temp query file")?;
    for q in queries {
        writeln!(temp_query_file, ">{}\n{}", q.id, q.seq)
            .context("Failed to write query sequence to temp file")?;
    }
    temp_query_file.flush()?;
    let query_path = temp_query_file.path();

    let db1_path = data_dir.join("prrsv1").join("reference_db");
    let db2_path = data_dir.join("prrsv2").join("reference_db");

    let top_scores_v1 = run_blastn_batch(query_path, &db1_path, threads)?;
    let top_scores_v2 = run_blastn_batch(query_path, &db2_path, threads)?;

    let mut v1 = Vec::new();
    let mut v2 = Vec::new();
    let mut unassigned = Vec::new();

    for q in queries {
        let score_v1 = top_scores_v1.get(&q.id).copied().unwrap_or(0.0);
        let score_v2 = top_scores_v2.get(&q.id).copied().unwrap_or(0.0);

        if score_v1 == 0.0 && score_v2 == 0.0 {
            eprintln!("[prrsifier] warning: {} yielded no BLAST hits (unassigned)", q.id);
            unassigned.push(q.clone());
        } else if score_v1 > score_v2 {
            v1.push(q.clone());
        } else {
            v2.push(q.clone());
        }
    }

    Ok(SpeciesAssignment {
        prrsv1: v1,
        prrsv2: v2,
        unassigned,
    })
}

fn run_blastn_batch(
    query_path: &Path,
    db_path: &Path,
    threads: usize,
) -> Result<HashMap<String, f64>> {
    let output = Command::new("blastn")
        .arg("-query")
        .arg(query_path)
        .arg("-db")
        .arg(db_path)
        .arg("-outfmt")
        .arg("6 qseqid bitscore")
        .arg("-max_target_seqs")
        .arg("5")
        .arg("-num_threads")
        .arg(threads.to_string())
        .output()
        .context("Failed to execute blastn.")?;

    if !output.status.success() {
        bail!("blastn error: {}", String::from_utf8_lossy(&output.stderr));
    }

    let stdout = String::from_utf8_lossy(&output.stdout);
    let mut top_scores: HashMap<String, f64> = HashMap::new();

    for line in stdout.lines() {
        let mut parts = line.split('\t');
        if let (Some(qseqid), Some(score_str)) = (parts.next(), parts.next()) {
            if let Ok(score) = score_str.parse::<f64>() {
                top_scores
                    .entry(qseqid.to_string())
                    .and_modify(|e| {
                        if score > *e {
                            *e = score;
                        }
                    })
                    .or_insert(score);
            }
        }
    }

    Ok(top_scores)
}