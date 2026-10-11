from Bio import SeqIO

from Bio import SeqIO

record = SeqIO.read("AF066183.gb", "genbank")
print(f"Record ID: {record.id}, length: {len(record.seq)} nt")

for feature in record.features:
    if feature.type != "CDS":
        continue

    note = " ".join(feature.qualifiers.get("note", []))
    product = " ".join(feature.qualifiers.get("product", []))
    gene = " ".join(feature.qualifiers.get("gene", []))

    if "ORF5" in note or "ORF5" in product or "ORF5" in gene or "GP5" in product:
        orf5_seq = feature.extract(record.seq)
        print(f"Found ORF5: {feature.location}")
        print(f"Length: {len(orf5_seq)} nt")
        print(f"First 60 nt: {orf5_seq[:60]}")