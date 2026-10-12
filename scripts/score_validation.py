#!/usr/bin/env python3
"""
Score prrsifier validation results.

Reports:
  - Overall accuracy
  - Breakdown by flag (Classified vs Novel/Unclassified)
  - Per-lineage accuracy
  - Confusion matrix for misclassifications
  - For held-out lineages: did the classifier correctly flag them?
"""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--truth", default="scratch/ref_test_truth.tsv")
    p.add_argument("--preds", default="scratch/ref_test_predictions.tsv")
    p.add_argument("--hold-out", default="",
                   help="Comma-separated lineages that were held out entirely")
    return p.parse_args()


def norm_acc(acc: str) -> str:
    return acc.split("|")[0].split(".")[0]


def main():
    args = parse_args()
    hold_out = {x.strip() for x in args.hold_out.split(",") if x.strip()}

    truth = {}
    with open(args.truth) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            truth[norm_acc(row["accession"])] = row["lineage"]

    rows = []
    with open(args.preds) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            rows.append({
                "accession": norm_acc(row["query_id"]),
                "predicted": row["lineage"],
                "nearest_ref": row["nearest_ref"],
                "nearest_dist": float(row["nearest_dist"]),
                "confidence": float(row["confidence"]),
                "flag": row["flag"],
            })

    total = len(rows)
    correct = 0
    wrong = []
    by_flag = defaultdict(lambda: {"n": 0, "correct": 0})
    by_lineage = defaultdict(lambda: {"n": 0, "correct": 0, "flagged": 0})
    held_out_stats = defaultdict(lambda: {"n": 0, "correct": 0, "flagged": 0,
                                          "wrong_lineage": []})

    for r in rows:
        actual = truth.get(r["accession"], "?")
        is_correct = (r["predicted"] == actual)
        r["actual"] = actual
        r["is_correct"] = is_correct

        by_flag[r["flag"]]["n"] += 1
        by_lineage[actual]["n"] += 1
        if is_correct:
            correct += 1
            by_flag[r["flag"]]["correct"] += 1
            by_lineage[actual]["correct"] += 1
        else:
            wrong.append(r)
        if r["flag"] == "Novel/Unclassified":
            by_lineage[actual]["flagged"] += 1

        if actual in hold_out:
            held_out_stats[actual]["n"] += 1
            if r["flag"] == "Novel/Unclassified":
                held_out_stats[actual]["flagged"] += 1
            if is_correct:
                held_out_stats[actual]["correct"] += 1
            else:
                held_out_stats[actual]["wrong_lineage"].append(r["predicted"])

    # ---------- Report ----------
    print(f"\n=== Validation summary ===")
    print(f"Total queries:   {total}")
    print(f"Overall correct: {correct} ({100*correct/total:.1f}%)")
    print(f"Overall wrong:   {total-correct} ({100*(total-correct)/total:.1f}%)")

    print(f"\n--- Breakdown by flag ---")
    for flag, stats in sorted(by_flag.items()):
        acc = 100 * stats["correct"] / stats["n"] if stats["n"] else 0
        print(f"  {flag:22s} n={stats['n']:4d}  correct={stats['correct']:4d} "
              f"({acc:.1f}%)")

    print(f"\n--- Breakdown by true lineage ---")
    for lineage in sorted(by_lineage):
        s = by_lineage[lineage]
        acc = 100 * s["correct"] / s["n"] if s["n"] else 0
        held_marker = "  <-- HELD OUT" if lineage in hold_out else ""
        print(f"  {lineage:18s} n={s['n']:4d}  correct={s['correct']:4d} "
              f"({acc:5.1f}%)  flagged={s['flagged']:4d}{held_marker}")

    if hold_out:
        print(f"\n--- Held-out lineage behavior ---")
        for lineage in sorted(hold_out):
            s = held_out_stats[lineage]
            if s["n"] == 0:
                print(f"  {lineage}: no queries")
                continue
            flag_pct = 100 * s["flagged"] / s["n"]
            print(f"  {lineage}: n={s['n']}  flagged Novel/Unclassified={s['flagged']} "
                  f"({flag_pct:.1f}%)")
            if s["wrong_lineage"]:
                c = Counter(s["wrong_lineage"])
                print(f"    Misassigned to: {dict(c)}")

    if wrong:
        print(f"\n--- First 10 misclassifications ---")
        for r in wrong[:10]:
            print(f"  {r['accession']:12s} true={r['actual']:18s} "
                  f"pred={r['predicted']:18s} conf={r['confidence']:.3f} "
                  f"flag={r['flag']}")

        # Confidence distribution of errors
        print(f"\n--- Confidence distribution of errors ---")
        conf_buckets = Counter()
        for r in wrong:
            if r["confidence"] < 0.05:
                conf_buckets["<0.05"] += 1
            elif r["confidence"] < 0.10:
                conf_buckets["0.05-0.10"] += 1
            elif r["confidence"] < 0.20:
                conf_buckets["0.10-0.20"] += 1
            elif r["confidence"] < 0.50:
                conf_buckets["0.20-0.50"] += 1
            else:
                conf_buckets[">=0.50"] += 1
        for bucket in ["<0.05", "0.05-0.10", "0.10-0.20", "0.20-0.50", ">=0.50"]:
            if conf_buckets[bucket]:
                print(f"  conf {bucket:12s}: {conf_buckets[bucket]} errors")


if __name__ == "__main__":
    main()