use anyhow::{Context, Result, bail};
use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, Write};
use std::path::Path;
use std::process::Command;

use crate::Cli;
use crate::distance::patristic_distances;
use crate::io::{ClassifyRow, FastaRecord};
use crate::newick::Tree;

pub fn run_species(cli: &Cli, species: &str, queries: &[FastaRecord]) -> Result<Vec<ClassifyRow>> {
    const QUERY_PREFIX: &str = "QRY_";
    let species_dir = cli.data_dir.join(species);
    let ref_fasta_path = species_dir.join("reference_clean.fasta");
    let metadata_path = species_dir.join("reference_metadata.tsv");

    let ref_lineages = load_metadata(&metadata_path)?;

    let work_dir = match &cli.workdir {
        Some(dir) => {
            let path = dir.join(species);
            fs::create_dir_all(&path)?;
            path
        }
        None => std::env::temp_dir().join(format!("prrsifier_{}", species)),
    };

    let combined_fasta = work_dir.join("combined.fa");
    let aligned_fasta = work_dir.join("aligned.fa");
    let tree_path = work_dir.join("tree.nwk");

    let mut out_fasta =
        File::create(&combined_fasta).context("Failed to create combined FASTA file")?;

    let ref_seqs = fs::read_to_string(&ref_fasta_path).context(format!(
        "Failed to read reference FASTA at {}",
        ref_fasta_path.display()
    ))?;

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
        bail!("MAFFT failed: {}", String::from_utf8_lossy(&mafft_output.stderr));
    }
    fs::write(&aligned_fasta, &mafft_output.stdout)?;

    eprintln!("[prrsifier] [{}] Building phylogeny with FastTree...", species);
    let fasttree_output = Command::new("FastTree")
        .arg("-nt")
        .arg(&aligned_fasta)
        .output()
        .context("Failed to execute FastTree.")?;

    if !fasttree_output.status.success() {
        bail!("FastTree failed: {}", String::from_utf8_lossy(&fasttree_output.stderr));
    }

    fs::write(&tree_path, &fasttree_output.stdout)?;
    let newick_str = String::from_utf8_lossy(&fasttree_output.stdout);
    if !newick_str.trim_end().ends_with(';') {
        bail!("FastTree output does not look like Newick format");
    }

    eprintln!("[prrsifier] [{}] Calculating patristic distances...", species);
    let tree = Tree::parse(&newick_str).context("Failed to parse Newick tree")?;
    let mut results = Vec::new();

    for q in queries {
        let lookup_id = format!("{}{}", QUERY_PREFIX, q.id);
        let q_idx = match tree.tip_lookup.get(&lookup_id) {
            Some(&idx) => idx,
            None => {
                eprintln!("[prrsifier] warning: query {} dropped during tree generation", q.id);
                continue;
            }
        };

        let dists = patristic_distances(&tree, q_idx);

        // Filter distances to reference tips only
        let mut ref_dists: Vec<(String, f64)> = tree
            .tip_lookup
            .iter()
            .filter(|(ref_id, _)| ref_lineages.contains_key(*ref_id))
            .map(|(ref_id, &ref_idx)| (ref_id.clone(), dists[ref_idx]))
            .collect();

        if ref_dists.is_empty() {
            eprintln!("[prrsifier] warning: {} has no reference tips in tree", q.id);
            continue;
        }

        // Sort ascending by patristic distance
        ref_dists.sort_by(|a, b| {
            a.1.partial_cmp(&b.1)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.0.cmp(&b.0))
        });

        // Nearest reference (determines assigned lineage)
        let nearest = &ref_dists[0];
        let d1 = nearest.1;
        let assigned_lineage = ref_lineages
            .get(&nearest.0)
            .cloned()
            .unwrap_or_else(|| "Unknown".to_string());

        // Find nearest reference belonging to a DIFFERENT lineage
        let second_diff = ref_dists.iter().find(|(rid, _)| {
            ref_lineages.get(rid).map(|l| l != &assigned_lineage).unwrap_or(false)
        });

        let (second_ref, d2) = match second_diff {
            Some((rid, dist)) => (rid.clone(), *dist),
            None => ("None".to_string(), f64::INFINITY),
        };

        // Calibrated Confidence Calculation
        let confidence = if d1 == 0.0 {
            1.0
        } else if d2.is_infinite() {
            1.0
        } else {
            (d2 - d1) / d1
        };

        // Two-Tier Gate: Absolute distance gate + Relative margin gate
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
            nearest_ref: nearest.0.clone(),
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
    let file = File::open(path).with_context(|| format!("Failed to open metadata: {}", path.display()))?;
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
                bail!("Metadata {} missing 'accession' or 'lineage' columns", path.display());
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