# src/build_reference.py
from Bio import SeqIO
import csv
import re
import sys

LOCATION_RE = re.compile(
    r"^(?:USA|Canada|China|Korea|Japan|Spain|Italy|Germany|Netherlands|"
    r"Denmark|Thailand|Vietnam|Mexico|Russia|Poland|Hungary|Belgium|"
    r"France|UK|United Kingdom|Taiwan|Philippines|Malaysia|Brazil)(?::\w+)?$"
)
YEAR_RE = re.compile(r"^\d{4}$")
RFLP_RE = re.compile(r"^\d+-\d+-\d+$")
LINEAGE_RE = re.compile(r"^L\d{1,2}[A-Z]?(?:\.\d+|-unclade)?$")

def parse_yimim_header(header):
    parts = [p.strip() for p in header.split("|")]
    if len(parts) < 3:
        return None

    meta = {
        "accession": parts[0],
        "strain":    parts[1] if len(parts) > 1 else "",
        "year":      "",
        "location":  "",
        "rflp":      "",
        "lineage":   "",
        "note":      "",
    }

    # Classify every field after strain by pattern, not position
    notes = []
    for p in parts[2:]:
        if YEAR_RE.match(p):
            meta["year"] = p
        elif RFLP_RE.match(p):
            meta["rflp"] = p
        elif LOCATION_RE.match(p):
            meta["location"] = p
        elif LINEAGE_RE.match(p):
            meta["lineage"] = p
        else:
            notes.append(p)

    meta["note"] = ";".join(notes)

    # Reject records with no identifiable lineage
    if not meta["lineage"]:
        return None

    return meta

def build_reference(fasta_path, out_fasta, out_tsv):
    records = list(SeqIO.parse(fasta_path, "fasta"))
    print(f"Loaded {len(records)} sequences from {fasta_path}")

    good, bad = [], []
    for rec in records:
        meta = parse_yimim_header(rec.description)
        if meta is None:
            bad.append(rec.id)
            continue
        # Normalize the FASTA ID to just the accession so downstream tools
        # (MAFFT, FastTree, Augur) don't choke on pipes
        rec.id = meta["accession"]
        rec.description = ""
        good.append((rec, meta))

    print(f"Parsed: {len(good)} | Unparseable: {len(bad)}")
    if bad:
        print("First 5 unparseable:", bad[:5])

    # Write cleaned FASTA
    with open(out_fasta, "w") as f:
        SeqIO.write([rec for rec, _ in good], f, "fasta")

    # Write metadata TSV
    with open(out_tsv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "accession", "strain", "year", "location", "rflp", "lineage", "note"
        ], delimiter="\t")
        writer.writeheader()
        for _, meta in good:
            writer.writerow(meta)

    # Lineage distribution
    from collections import Counter
    counts = Counter(meta["lineage"] for _, meta in good)
    print("\nLineage distribution:")
    for lineage, n in sorted(counts.items()):
        print(f"  {lineage:8s} {n:5d}")

if __name__ == "__main__":
    build_reference(
        "data/yimim_2024/references.fasta",
        "data/prrsv2/reference_clean.fasta",
        "data/prrsv2/reference_metadata.tsv",
    )