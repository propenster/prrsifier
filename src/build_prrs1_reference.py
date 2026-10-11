# src/build_prrsv1_reference.py
"""
End-to-end assembly of the PRRSV-1 reference set.

Inputs (must already exist):
    data/prrsv1/sequences.fasta           # 25 Zeller scaffolds
    data/prrsv1/fetched_sequences.fasta   # ~965 from NCBI
    data/prrsv1/tree_tips_metadata.tsv    # 967 tips with lineage labels
    data/prrsv1/lelystad_orf5.fasta       # 1 ORF5 reference for BLAST rescue

Outputs:
    data/prrsv1/reference_clean.fasta
    data/prrsv1/reference_metadata.tsv
"""
import csv
import io
import os
import subprocess
import tempfile
import warnings
from collections import Counter

from Bio import SeqIO
from Bio.Seq import Seq

warnings.filterwarnings("ignore", category=DeprecationWarning)

SCRATCH = "scratch"
os.makedirs(SCRATCH, exist_ok=True)


def normalize_acc(acc: str) -> str:
    """Strip pipe-delimited extras and version suffix."""
    return acc.split("|")[0].split(".")[0]


# ---------- Step 1: load all candidate sequences ----------
all_seqs = {}
for path in ["data/prrsv1/sequences.fasta", "data/prrsv1/fetched_sequences.fasta"]:
    for rec in SeqIO.parse(path, "fasta"):
        key = normalize_acc(rec.id)
        if key not in all_seqs or len(rec.seq) < len(all_seqs[key].seq):
            all_seqs[key] = rec
print(f"Loaded {len(all_seqs)} unique sequences")


# ---------- Step 2: load tree tip metadata ----------
meta = {}
with open("data/prrsv1/tree_tips_metadata.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        meta[normalize_acc(row["accession"])] = row
print(f"Loaded {len(meta)} tree tip metadata rows")


# ---------- Step 3: join ----------
good = []
for acc, rec in all_seqs.items():
    if acc in meta:
        rec.id = acc
        rec.description = ""
        good.append((rec, meta[acc]))
print(f"Joined: {len(good)} sequences with lineage labels")


# ---------- Step 4: ORF5 extraction helpers ----------
def extract_orf5_from_annotation(record):
    """Try annotation-based extraction first."""
    for feature in record.features if hasattr(record, "features") else []:
        if feature.type != "CDS":
            continue
        labels = " ".join(
            feature.qualifiers.get(k, [""])[0]
            for k in ("gene", "product", "note")
            if k in feature.qualifiers
        ).lower()
        if "orf5" in labels or "gp5" in labels:
            try:
                seq = feature.extract(record.seq)
                if 550 <= len(seq) <= 750:
                    return seq
            except Exception:
                pass
    return None


def make_lelystad_blastdb():
    ref = os.path.join(SCRATCH, "lelystad_orf5.fasta")
    SeqIO.write(SeqIO.read("data/prrsv1/lelystad_orf5.fasta", "fasta"),
                ref, "fasta")
    subprocess.run(
        ["makeblastdb", "-in", ref, "-dbtype", "nucl", "-out", f"{ref}.db"],
        check=True, capture_output=True,
    )
    return f"{ref}.db"


def extract_orf5_by_blast(record, db_path):
    """BLAST the record against Lelystad ORF5 and slice the aligned region."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as f:
        SeqIO.write(record, f.name, "fasta")
        query_file = f.name
    try:
        result = subprocess.run(
            ["blastn", "-query", query_file, "-db", db_path,
             "-outfmt", "6 qstart qend length gaps sstrand",
             "-evalue", "1e-10"],
            capture_output=True, text=True,
        )
        for line in result.stdout.strip().split("\n"):
            if not line:
                continue
            qstart, qend, length, gaps, strand = line.split("\t")
            if strand != "plus":
                continue
            qstart, qend = int(qstart), int(qend)
            seq = record.seq[qstart - 1:qend]
            if 550 <= len(seq) <= 750:
                return seq
    finally:
        os.unlink(query_file)
    return None


# ---------- Step 5: handle the non-ORF5-length sequences ----------
short_orf5 = [(r, m) for r, m in good if 550 <= len(r.seq) <= 750]
genomes    = [(r, m) for r, m in good if len(r.seq) > 14000]
mid_frags  = [(r, m) for r, m in good if 700 <= len(r.seq) <= 14000]
print(f"Short ORF5: {len(short_orf5)} | Genomes: {len(genomes)} | Fragments: {len(mid_frags)}")

db_path = make_lelystad_blastdb()

# Extract from genomes (annotation is likely absent, so BLAST handles it)
fixed_genomes = []
for rec, m in genomes:
    seq = extract_orf5_from_annotation(rec) or extract_orf5_by_blast(rec, db_path)
    if seq is not None:
        new = rec[:]
        new.seq = seq
        new.id = rec.id
        new.description = ""
        fixed_genomes.append((new, m))
print(f"Rescued from genomes: {len(fixed_genomes)} / {len(genomes)}")

# Rescue the intermediate fragments
rescued_frags = []
for rec, m in mid_frags:
    seq = extract_orf5_by_blast(rec, db_path)
    if seq is not None:
        new = rec[:]
        new.seq = seq
        new.id = rec.id
        new.description = ""
        rescued_frags.append((new, m))
        print(f"  ✓ {rec.id} -> {len(seq)} bp")
    else:
        print(f"  ✗ {rec.id} -> no ORF5 region found")
print(f"Rescued from fragments: {len(rescued_frags)} / {len(mid_frags)}")


# ---------- Step 6: final assembly ----------
final_set = short_orf5 + fixed_genomes + rescued_frags

# Deduplicate by normalized accession
seen = set()
deduped = []
for rec, m in final_set:
    acc = normalize_acc(rec.id)
    if acc in seen:
        continue
    seen.add(acc)
    deduped.append((rec, m))

# Final sanity check
bad = [(r.id, len(r.seq)) for r, _ in deduped if not (550 <= len(r.seq) <= 750)]
if bad:
    print(f"WARNING: {len(bad)} sequences outside 550-750 bp range:")
    for b in bad[:5]:
        print(f"  {b}")
else:
    print("All sequences are ORF5-length (550-750 bp)")

print(f"\nFinal PRRSV-1 reference set: {len(deduped)} sequences")

with open("data/prrsv1/reference_clean.fasta", "w") as f:
    SeqIO.write([r for r, _ in deduped], f, "fasta")

with open("data/prrsv1/reference_metadata.tsv", "w", newline="") as f:
    writer = csv.DictWriter(f, delimiter="\t",
        fieldnames=["accession", "strain", "year", "location", "lineage"])
    writer.writeheader()
    for _, m in deduped:
        writer.writerow({k: m.get(k, "") for k in writer.fieldnames})

counts = Counter(m["lineage"] for _, m in deduped)
print("\nLineage distribution:")
for lineage, n in sorted(counts.items()):
    print(f"  {lineage:18s} {n:5d}")