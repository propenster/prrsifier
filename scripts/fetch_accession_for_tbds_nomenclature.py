#!/usr/bin/env python3
"""
Replace 'tbd' in FASTA headers with the primary accession of a
100% query-coverage, low-E-value BLAST hit from NCBI nt.
"""

import os
import re
import sys
import time
from Bio import SeqIO
from Bio.Blast import NCBIWWW, NCBIXML

# ── NCBI settings ──────────────────────────────────────────────
# IMPORTANT: For BLAST, the email is set as a module variable, not a function argument.
NCBIWWW.email = "faith508@iastate.edu"   # Required by NCBI
# Optional: API key can be set via environment variable for higher rate limits
# NCBIWWW.api_key = os.environ.get("NCBI_API_KEY")  # Uncomment if using an API key

# ── BLAST parameters ──────────────────────────────────────────
BLAST_PROGRAM = "blastn"
BLAST_DATABASE = "nt"
HITLIST_SIZE   = 50          # Grab a few hits so we can filter
EXPECT         = 1e-10       # Only consider hits with E <= this
MIN_QUERY_COVERAGE = 100.0   # Require FULL query coverage
MIN_IDENTITY       = 99.0    # Optional safety: near-identical only


def header_key(description: str) -> str:
    """Extract the 'tbd|...' part of the description for reporting."""
    m = re.search(r"(tbd\|\S+)", description)
    return m.group(1) if m else description


def best_primary_accession(record):
    """
    BLAST one SeqRecord and return the primary accession of the
    best hit that meets the coverage / E-value criteria.
    Returns None if no acceptable hit is found.
    """
    print(f"  BLASTing {record.id} ({len(record.seq)} nt) …", end=" ", flush=True)

    try:
        # FIX: Removed the 'email' argument; it is now set via NCBIWWW.email
        handle = NCBIWWW.qblast(
            program=BLAST_PROGRAM,
            database=BLAST_DATABASE,
            sequence=str(record.seq),
            hitlist_size=HITLIST_SIZE,
            expect=EXPECT,
        )
    except Exception as e:
        print(f"NCBI error → {e}")
        return None

    try:
        blast_record = NCBIXML.read(handle)
    finally:
        handle.close()

    if not blast_record.alignments:
        print("no hits")
        return None

    query_len = blast_record.query_length

    for alignment in blast_record.alignments:
        for hsp in alignment.hsps:
            # Query coverage = aligned query bases / total query length
            coverage = (hsp.align_length / query_len) * 100.0
            identity = (hsp.identities / hsp.align_length) * 100.0

            if coverage < MIN_QUERY_COVERAGE:
                continue
            if hsp.expect > EXPECT:
                continue
            if identity < MIN_IDENTITY:
                continue

            # Prefer the accession with a version; fall back to the first token
            acc = alignment.accession or alignment.hit_id.split("|")[0]
            print(f"{acc}  (cov={coverage:.1f}%, E={hsp.expect:.2e}, "
                  f"id={identity:.1f}%)")
            return acc

    print("no hit met coverage/E-value criteria")
    return None


def replace_tbd_in_header(record, new_accession: str):
    """
    Replace the literal 'tbd' token in the FASTA description
    with *new_accession*, leaving everything else unchanged.
    """
    # Replace only the first occurrence of 'tbd' as a standalone token
    record.description = re.sub(r"\btbd\b", new_accession,
                                record.description, count=1)
    # Also update the record.id so SeqIO.write emits the new header correctly
    record.id = record.description.split()[0]
    return record


def main(in_fasta: str, out_fasta: str):
    records = list(SeqIO.parse(in_fasta, "fasta"))
    print(f"Loaded {len(records)} records from {in_fasta}\n")

    resolved = []
    for i, rec in enumerate(records, 1):
        if "tbd" not in rec.description:
            resolved.append(rec)
            continue

        print(f"[{i}/{len(records)}] {header_key(rec.description)}")
        accession = best_primary_accession(rec)

        if accession:
            rec = replace_tbd_in_header(rec, accession)
            resolved.append(rec)
        else:
            print(f"  ⚠  no replacement found for {rec.id} — leaving as-is")
            resolved.append(rec)

        # small safety delay; qblast already throttles, but this is cheap
        time.sleep(0.1)

    # Write the updated FASTA
    with open(out_fasta, "w") as fh:
        SeqIO.write(resolved, fh, "fasta")
    print(f"\nWrote {len(resolved)} records → {out_fasta}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(f"Usage: {sys.argv[0]} <input.fasta> <output.fasta>")
    main(sys.argv[1], sys.argv[2])