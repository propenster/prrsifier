#!/usr/bin/env python3
"""
Split a PRRSV reference set for leave-one-out or held-out-clade validation.

Two modes:
  1. Stratified sampling (default): ~20% of each lineage goes to test.
  2. Held-out clade: all sequences from HOLD_OUT lineages go to test, and
     none of them appear in training. This is the harder generalization test.

Usage:
    python scripts/split_ref.py --species prrsv1
    python scripts/split_ref.py --species prrsv2 --n-test 100
    python scripts/split_ref.py --species prrsv1 --hold-out L1.1A,L1.5
"""
import argparse
import csv
import random
import sys
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--species", default="prrsv1",
                   choices=["prrsv1", "prrsv2"])
    p.add_argument("--n-test", type=int, default=50,
                   help="Target size of test set (stratified mode only)")
    p.add_argument("--hold-out", default="",
                   help="Comma-separated lineage labels to hold out entirely. "
                        "If provided, stratified sampling is disabled for those "
                        "lineages and ALL their sequences go to test.")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--scratch", default="scratch")
    return p.parse_args()


def norm_acc(rec_id: str) -> str:
    return rec_id.split("|")[0].split(".")[0]


def main():
    args = parse_args()
    random.seed(args.seed)

    ref_fasta = Path(f"data/{args.species}/reference_clean.fasta")
    ref_meta  = Path(f"data/{args.species}/reference_metadata.tsv")
    scratch   = Path(args.scratch)
    scratch.mkdir(exist_ok=True)

    if not ref_fasta.exists() or not ref_meta.exists():
        sys.exit(f"Missing input files under data/{args.species}/")

    hold_out = [x.strip() for x in args.hold_out.split(",") if x.strip()]

    # ---------- Load metadata ----------
    meta = {}
    with open(ref_meta) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            meta[row["accession"]] = row["lineage"]

    # ---------- Load records ----------
    records = list(SeqIO.parse(ref_fasta, "fasta"))
    print(f"[{args.species}] Total records: {len(records)}")

    # ---------- Group by lineage ----------
    by_lineage = defaultdict(list)
    for rec in records:
        acc = norm_acc(rec.id)
        if acc not in meta:
            continue
        by_lineage[meta[acc]].append(rec)

    total_lineages = len(by_lineage)
    print(f"[{args.species}] Distinct lineages: {total_lineages}")
    if hold_out:
        print(f"[{args.species}] Hold-out lineages: {hold_out}")
        missing = [l for l in hold_out if l not in by_lineage]
        if missing:
            print(f"[{args.species}] WARNING: hold-out lineages not found: {missing}")

    test_recs, train_recs = [], []

    # ---------- Held-out lineages: all to test ----------
    for lineage in hold_out:
        for rec in by_lineage.pop(lineage, []):
            test_recs.append(rec)

    # ---------- Remaining lineages: stratified sampling ----------
    if by_lineage:
        per_lineage = max(1, args.n_test // len(by_lineage))
        for lineage, recs in sorted(by_lineage.items()):
            random.shuffle(recs)
            # Retain singletons in training to preserve reference lineage topology
            if len(recs) < 2:
                train_recs.extend(recs)
                continue
            n = min(per_lineage, max(1, len(recs) // 5))
            # Guarantee at least 1 representative remains in training
            n = min(n, len(recs) - 1)
            test_recs.extend(recs[:n])
            train_recs.extend(recs[n:])

    # ---------- Sanity checks ----------
    train_accs = {norm_acc(r.id) for r in train_recs}
    test_accs  = {norm_acc(r.id) for r in test_recs}
    overlap = train_accs & test_accs
    if overlap:
        print(f"[{args.species}] WARNING: {len(overlap)} accessions in both sets: "
              f"{sorted(overlap)[:5]}")
        sys.exit(1)

    if not test_recs:
        sys.exit("Empty test set — check --hold-out or --n-test")

    # Verify hold-out lineages are fully absent from training
    for lineage in hold_out:
        leaked = [r for r in train_recs if meta.get(norm_acc(r.id)) == lineage]
        if leaked:
            sys.exit(f"LEAKAGE: {len(leaked)} {lineage} sequences in training set")

    print(f"[{args.species}] Test set:  {len(test_recs)} sequences")
    print(f"[{args.species}] Train set: {len(train_recs)} sequences")

    # ---------- Write outputs ----------
    SeqIO.write(train_recs, scratch / "ref_train.fasta", "fasta")
    SeqIO.write(test_recs,  scratch / "ref_test.fasta",  "fasta")

    with open(scratch / "ref_test_truth.tsv", "w") as f:
        f.write("accession\tlineage\n")
        for rec in test_recs:
            acc = norm_acc(rec.id)
            f.write(f"{acc}\t{meta[acc]}\n")

    # ---------- Lineage breakdown ----------
    from collections import Counter
    test_by_lin  = Counter(meta[norm_acc(r.id)] for r in test_recs)
    train_by_lin = Counter(meta[norm_acc(r.id)] for r in train_recs)
    print(f"\n[{args.species}] Test-set lineage distribution:")
    for lin, n in sorted(test_by_lin.items()):
        marker = "  <-- HELD OUT" if lin in hold_out else ""
        print(f"    {lin:18s} {n:4d}{marker}")

    print(f"\nWrote {scratch}/ref_train.fasta, {scratch}/ref_test.fasta, "
          f"{scratch}/ref_test_truth.tsv")


if __name__ == "__main__":
    main()