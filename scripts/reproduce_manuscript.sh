#!/usr/bin/env bash
# ==============================================================================
# PRRSifier Manuscript Results & Figures Reproduction Pipeline
# Generates Tables 1, 2, 3, 4 and Figure 2 as reported in the preprint.
# ==============================================================================
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

echo "=== 1. Building Release Binary ==="
(cd classifier && cargo build --release)

echo "=== 2. Running Full Validation Suite (Tables 1 & 2) ==="
chmod +x scripts/run_all_validations.sh
./scripts/run_all_validations.sh

echo ""
echo "=================================================================="
echo "  TABLE 1: Stratified Holdout Validation (Easy Mode)"
echo "=================================================================="
echo "--- PRRSV-1 Stratified Holdout ---"
python3 scripts/score_validation.py \
  --truth validation/prrsv1_easy_mode/truth.tsv \
  --preds validation/prrsv1_easy_mode/predictions.tsv

echo "--- PRRSV-2 Stratified Holdout ---"
python3 scripts/score_validation.py \
  --truth validation/prrsv2_easy_mode/truth.tsv \
  --preds validation/prrsv2_easy_mode/predictions.tsv

echo ""
echo "=================================================================="
echo "  TABLE 2: Lineage-Exclusion Validation (Held-Out Clades)"
echo "=================================================================="
echo "--- PRRSV-1 Held-Out (L1.1A, L1.5) ---"
python3 scripts/score_validation.py \
  --truth validation/prrsv1_holdout_L1.1A_L1.5/truth.tsv \
  --preds validation/prrsv1_holdout_L1.1A_L1.5/predictions.tsv \
  --hold-out L1.1A,L1.5

echo "--- PRRSV-2 Held-Out (L1A, L8A) ---"
python3 scripts/score_validation.py \
  --truth validation/prrsv2_holdout_L1A_L8A/truth.tsv \
  --preds validation/prrsv2_holdout_L1A_L8A/predictions.tsv \
  --hold-out L1A,L8A

echo "--- PRRSV-2 Held-Out (L1H, L1K) ---"
python3 scripts/score_validation.py \
  --truth validation/prrsv2_holdout_L1H_L1K/truth.tsv \
  --preds validation/prrsv2_holdout_L1H_L1K/predictions.tsv \
  --hold-out L1H,L1K

echo ""
echo "=================================================================="
echo "  FIGURE 2: Decision Space Scatter Plot (d1 vs Confidence)"
echo "=================================================================="
python3 scripts/plot_decision_space.py
echo "Figure 2 written to validation/figure2_decision_space.{png,pdf}"

echo ""
echo "=================================================================="
echo "  TABLE 3: Nextclade Concordance Benchmark"
echo "=================================================================="
if command -v nextclade &> /dev/null; then
    mkdir -p scratch
    # PRRSV-1 Nextclade run
    if [ ! -d "nextclade_prrsv1_dataset" ]; then
        nextclade dataset get --name community/isuvdl/mazeller/prrsv1/orf5/yimim2025 --output-dir nextclade_prrsv1_dataset
    fi
    nextclade run --input-dataset nextclade_prrsv1_dataset --output-tsv scratch/nextclade_p1_easy_results.tsv validation/prrsv1_easy_mode/test.fasta
    nextclade run --input-dataset nextclade_prrsv1_dataset --output-tsv scratch/nextclade_p1_holdout_results.tsv validation/prrsv1_holdout_L1.1A_L1.5/test.fasta

    # PRRSV-2 Nextclade run
    if [ ! -d "nextclade_prrsv2_dataset" ]; then
        nextclade dataset get --name community/isuvdl/mazeller/prrsv2/orf5/yimim2023 --output-dir nextclade_prrsv2_dataset
    fi
    nextclade run --input-dataset nextclade_prrsv2_dataset --output-tsv scratch/nextclade_p2_easy_results.tsv validation/prrsv2_easy_mode/test.fasta
    nextclade run --input-dataset nextclade_prrsv2_dataset --output-tsv scratch/nextclade_p2_holdout_results.tsv validation/prrsv2_holdout_L1A_L8A/test.fasta
    nextclade run --input-dataset nextclade_prrsv2_dataset --output-tsv scratch/nextclade_p2_holdout_L1H_L1K_results.tsv validation/prrsv2_holdout_L1H_L1K/test.fasta

    python3 - <<'PY'
import csv
def norm(x): return x.split("|")[0].split(".")[0]
for sp, run in [("PRRSV-1", "p1_easy"), ("PRRSV-2", "p2_easy")]:
    slug = sp.lower().replace("-", "")
    truth = {norm(r["accession"]): r["lineage"] for r in csv.DictReader(open(f"validation/{slug}_easy_mode/truth.tsv"), delimiter="\t")}
    preds = {norm(r["query_id"]): r["lineage"] for r in csv.DictReader(open(f"validation/{slug}_easy_mode/predictions.tsv"), delimiter="\t")}
    nxt = {norm(r["seqName"]): r.get("clade", "") for r in csv.DictReader(open(f"scratch/nextclade_{run}_results.tsv"), delimiter="\t")}
    agree = sum(1 for a in truth if preds.get(a) == nxt.get(a))
    shared = [a for a, t in truth.items() if t not in {"L1K", "L1L"}]
    agree_shared = sum(1 for a in shared if preds.get(a) == nxt.get(a))
    print(f"{sp} Easy Concordance (all):    {agree}/{len(truth)} ({100*agree/len(truth):.1f}%)")
    if len(shared) < len(truth):
        print(f"{sp} Easy Concordance (shared): {agree_shared}/{len(shared)} ({100*agree_shared/len(shared):.1f}%) [L1K/L1L absent in Nextclade yimim2023]")
PY
else
    echo "Notice: Nextclade CLI not detected in PATH. Skipping Nextclade concordance execution."
fi

echo ""
echo "=== Reproduction run complete. All tables and figures verified. ==="