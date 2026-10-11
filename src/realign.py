from Bio import SeqIO
from Bio.Blast.Applications import NcbiblastnCommandline
from Bio.Blast import NCBIXML
import os, tempfile

# Build a tiny BLAST DB from the Lelystad ORF5 reference
os.makedirs("scratch", exist_ok=True)
ref = "scratch/lelystad_orf5.fasta"
SeqIO.write(SeqIO.read("data/prrsv1/lelystad_orf5.fasta", "fasta"), ref, "fasta")
os.system(f"makeblastdb -in {ref} -dbtype nucl -out {ref}.db > /dev/null 2>&1")

def extract_orf5_by_blast(record):
    """
    BLAST the query against Lelystad ORF5; return the aligned substring
    if the alignment covers >80% of the 600 bp reference.
    """
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as f:
        SeqIO.write(record, f.name, "fasta")
        query_file = f.name

    try:
        result = NcbiblastnCommandline(
            query=query_file, db=f"{ref}.db",
            outfmt="5",  # XML
            evalue=1e-10,
        )()[0]

        for blast_record in NCBIXML.parse(__import__("io").StringIO(result)):
            for aln in blast_record.alignments:
                for hsp in aln.hsps:
                    # How much of the 600 bp reference does this cover?
                    ref_cover = (hsp.align_length - hsp.gaps) / len(hsp.sbjct.replace("-", ""))
                    if ref_cover < 0.8:
                        continue
                    # Extract the aligned query region
                    q_start = hsp.query_start - 1  # 0-based
                    q_end = hsp.query_end
                    seq = record.seq[q_start:q_end]
                    if 550 <= len(seq) <= 750:
                        return seq
    finally:
        os.unlink(query_file)

    return None

# Process each intermediate
intermediates = [(rec, meta) for rec, meta in good if 700 <= len(rec.seq) <= 14000]

rescued = []
dropped = []
for rec, meta in intermediates:
    orf5 = extract_orf5_by_blast(rec)
    if orf5 is not None:
        new_rec = rec[:]
        new_rec.seq = orf5
        new_rec.id = rec.id
        new_rec.description = ""
        rescued.append((new_rec, meta))
        print(f"  ✓ {rec.id:12s} -> rescued {len(orf5)} bp")
    else:
        dropped.append(rec.id)
        print(f"  ✗ {rec.id:12s} -> no ORF5 region found")

print(f"\nRescued: {len(rescued)} / {len(intermediates)}")
print(f"Dropped: {len(dropped)}")