use anyhow::{Context, Result};
use needletail::parse_fastx_file;
use std::{fs::File, io::BufWriter, path::Path};

#[derive(Debug, Clone)]
pub struct FastaRecord {
    pub id: String,
    pub seq: String,
}

pub fn read_fasta<P: AsRef<Path>>(path: P) -> Result<Vec<FastaRecord>> {
    let path_ref = path.as_ref();
    let mut reader =
        parse_fastx_file(path_ref).with_context(|| format!("opening {}", path_ref.display()))?;

    let mut records = Vec::new();
    while let Some(result) = reader.next() {
        let rec = result.with_context(|| "reading FASTA record")?;

        let raw_id = String::from_utf8_lossy(rec.id()).into_owned();
        let id = raw_id
            .split_once(char::is_whitespace)
            .map(|(id, _)| id.to_string())
            .unwrap_or(raw_id);

        let seq = String::from_utf8_lossy(&rec.seq())
            .into_owned()
            .to_uppercase();

        records.push(FastaRecord { id, seq });
    }

    Ok(records)
}

#[derive(Debug, serde::Serialize)]
pub struct ClassifyRow {
    pub query_id: String,
    pub species: String,
    pub lineage: String,
    pub nearest_ref: String,
    pub nearest_dist: f64,
    pub second_ref: String,
    pub second_dist: f64,
    pub confidence: f64,
    pub flag: String,
}

pub fn write_results<P: AsRef<Path>>(path: P, rows: &[ClassifyRow]) -> Result<()> {
    let file = File::create(&path)?;
    let mut wtr = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(BufWriter::new(file));
    for row in rows {
        wtr.serialize(row)?;
    }
    wtr.flush()?;
    Ok(())
}
