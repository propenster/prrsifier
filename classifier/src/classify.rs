use anyhow::{Context, Result, bail};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, ErrorKind, Write};
use std::path::Path;
use std::process::{Command, Output};
use tempfile::TempDir;

use crate::Cli;
use crate::distance::nearest_two_lineages;
use crate::io::{ClassifyRow, FastaRecord};
use crate::newick::Tree;

fn run_fasttree(aligned_fasta: &Path) -> Result<Output> {
    match Command::new("FastTree")
        .arg("-nt")
        .arg(aligned_fasta)
        .output()
    {
        Ok(out) => Ok(out),
        Err(e) if e.kind() == ErrorKind::NotFound => Command::new("fasttree")
            .arg("-nt")
            .arg(aligned_fasta)
            .output()
            .context("Failed to execute FastTree (tried 'FastTree' and 'fasttree')."),
        Err(e) => Err(e).context("Failed to execute FastTree."),
    }
}

pub fn run_species(cli: &Cli, species: &str, queries: &[FastaRecord]) -> Result<Vec<ClassifyRow>> {
    const QUERY_PREFIX: &str = "QRY_";
    let species_dir = cli.data_dir.join(species);
    let ref_fasta_path = species_dir.join("reference_clean.fasta");
    let metadata_path = species_dir.join("reference_metadata.tsv");

    let ref_lineages = load_metadata(&metadata_path)?;

    // Keep TempDir alive for the scope of this function when --workdir is omitted.
    let _ephemeral_dir: Option<TempDir>;
    let work_dir = match &cli.workdir {
        Some(dir) => {
            _ephemeral_dir = None;
            let path = dir.join(species);
            fs::create_dir_all(&path)?;
            path
        }
        None => {
            let td = tempfile::Builder::new()
                .prefix(&format!("prrsifier_{}_", species))
                .tempdir()
                .context("Failed to create temporary working directory")?;
            let path = td.path().to_path_buf();
            _ephemeral_dir = Some(td);
            path
        }
    };

    let combined_fasta = work_dir.join("combined.fa");
    let aligned_fasta = work_dir.join("aligned.fa");
    let tree_path = work_dir.join("tree.nwk");

    let mut out_fasta =
        File::create(&combined_fasta).context("Failed to create combined FASTA file")?;

    let ref_seqs = fs::read_to_string(&ref_fasta_path).with_context(|| {
        format!(
            "Failed to read reference FASTA at {}",
            ref_fasta_path.display()
        )
    })?;

    out_fasta.write_all(ref_seqs.as_bytes())?;
    if !ref_seqs.ends_with('\n') {
        out_fasta.write_all(b"\n")?;
    }
    for q in queries {
        writeln!(out_fasta, ">{}{}\n{}", QUERY_PREFIX, q.id, q.seq)?;
    }
    out_fasta.flush()?;

    eprintln!("[prrsifier] [{}] Aligning sequences with MAFFT...", species);
    let mafft_output = Command::new("mafft")
        .arg("--auto")
        .arg("--thread")
        .arg(cli.threads.to_string())
        .arg(&combined_fasta)
        .output()
        .context("Failed to execute MAFFT.")?;

    if !mafft_output.status.success() {
        bail!(
            "MAFFT failed: {}",
            String::from_utf8_lossy(&mafft_output.stderr)
        );
    }
    fs::write(&aligned_fasta, &mafft_output.stdout)?;

    eprintln!(
        "[prrsifier] [{}] Building phylogeny with FastTree...",
        species
    );
    let fasttree_output = run_fasttree(&aligned_fasta)?;

    if !fasttree_output.status.success() {
        bail!(
            "FastTree failed: {}",
            String::from_utf8_lossy(&fasttree_output.stderr)
        );
    }

    fs::write(&tree_path, &fasttree_output.stdout)?;
    let newick_str = String::from_utf8_lossy(&fasttree_output.stdout);
    if !newick_str.trim_end().ends_with(';') {
        bail!("FastTree output does not look like Newick format");
    }

    eprintln!(
        "[prrsifier] [{}] Resolving patristic distances (two-pass rerooting tree DP)...",
        species
    );
    let tree = Tree::parse(&newick_str).context("Failed to parse Newick tree")?;
    let nearest_idx = nearest_two_lineages(&tree, &ref_lineages);
    let mut results = Vec::with_capacity(queries.len());

    for q in queries {
        let lookup_id = format!("{}{}", QUERY_PREFIX, q.id);
        let q_idx = match tree.tip_lookup.get(&lookup_id) {
            Some(&idx) => idx,
            None => {
                eprintln!(
                    "[prrsifier] warning: query {} dropped during tree generation",
                    q.id
                );
                continue;
            }
        };

        let best = nearest_idx.best_for_node[q_idx];
        let Some(first) = best.first else {
            eprintln!("[prrsifier] warning: {} has no reference tips in tree", q.id);
            continue;
        };

        let d1 = first.dist;
        let nearest_ref = nearest_idx.ref_name(first).to_string();
        let assigned_lineage = nearest_idx.lineage_name(first).to_string();

        let (second_ref, d2) = match best.second {
            Some(sec) => (nearest_idx.ref_name(sec).to_string(), sec.dist),
            None => ("None".to_string(), f64::INFINITY),
        };

        // Calibrated Lineage Margin Confidence
        let confidence = if d1 == 0.0 || d2.is_infinite() {
            1.0
        } else {
            (d2 - d1) / d1
        };

        // Two-Tier Gate: Absolute distance ceiling + Relative margin gate
        let flag = if d1 > cli.max_distance {
            "Novel/Divergent".to_string()
        } else if confidence < cli.min_confidence {
            "Ambiguous/Boundary".to_string()
        } else {
            "Classified".to_string()
        };

        results.push(ClassifyRow {
            query_id: q.id.clone(),
            species: species.to_string(),
            lineage: assigned_lineage,
            nearest_ref,
            nearest_dist: d1,
            second_ref,
            second_dist: d2,
            confidence,
            flag,
        });
    }

    Ok(results)
}

fn load_metadata(path: &Path) -> Result<HashMap<String, String>> {
    let file =
        File::open(path).with_context(|| format!("Failed to open metadata: {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut map = HashMap::new();
    let mut acc_idx: Option<usize> = None;
    let mut lin_idx: Option<usize> = None;

    for (i, line_res) in reader.lines().enumerate() {
        let line = line_res?;
        if line.trim().is_empty() {
            continue;
        }
        let parts: Vec<&str> = line.split('\t').collect();
        if i == 0 {
            for (j, col) in parts.iter().enumerate() {
                match col.trim().to_lowercase().as_str() {
                    "accession" | "acc" | "id" => acc_idx = Some(j),
                    "lineage" => lin_idx = Some(j),
                    _ => {}
                }
            }
            if acc_idx.is_none() || lin_idx.is_none() {
                bail!(
                    "Metadata {} missing 'accession' or 'lineage' columns",
                    path.display()
                );
            }
            continue;
        }

        let a = acc_idx.unwrap();
        let l = lin_idx.unwrap();
        if parts.len() <= a.max(l) {
            continue;
        }
        let acc = parts[a].trim().to_string();
        let lineage = parts[l].trim().to_string();
        if !acc.is_empty() && !lineage.is_empty() {
            map.insert(acc, lineage);
        }
    }

    Ok(map)
}
