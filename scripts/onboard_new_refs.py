from Bio import SeqIO


def normalize_acc(acc: str) -> str:
    return acc.split("|")[0].split(".")[0]


ref_records = list(SeqIO.parse("data/prrsv2/bak_reference_clean.fasta", "fasta"))
seen_ids = {normalize_acc(rec.id) for rec in ref_records}
print(f"Length of seen already >>> {len(seen_ids)}")

other_path = "data/nomenclature-consortium/references.fasta"

added = skipped = 0
for rec in SeqIO.parse(other_path, "fasta"):
    key = normalize_acc(rec.id)
    if key in seen_ids:
        skipped += 1
        continue
    rec.seq = rec.seq.upper()
    ref_records.append(rec)
    seen_ids.add(key)
    added += 1

print(f"added={added}  skipped(dupes)={skipped}  total={len(ref_records)}")

out_path = "data/prrsv2/reference_merged.fasta"
with open(out_path, "w") as fh:
    SeqIO.write(ref_records, fh, "fasta")

print(f"wrote {len(ref_records)} records to {out_path}")