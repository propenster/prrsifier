#!/usr/bin/env bash
#
# Full prrsifier validation pipeline.
#
# Runs four leave-one-out validation modes:
#   1. PRRSV-1 easy mode (stratified, ~50 test seqs)
#   2. PRRSV-1 hold-out mode (L1.1A, L1.5 removed from reference)
#   3. PRRSV-2 easy mode (stratified, ~100 test seqs)
#   4. PRRSV-2 hold-out mode (L1A, L8A removed from reference)
#.  5. PRRSV-2 hold-out mode (L1H) from the Canada-Quebec data
#
# Always restores the full reference sets on exit.
# Logs everything to validation_run_<timestamp>.log

set -uo pipefail

# ---------- Logging ----------
LOG="validation_run_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee "$LOG") 2>&1

echo "================================================================"
echo "  prrsifier validation pipeline"
echo "  Started: $(date)"
echo "  Log:     $LOG"
echo "================================================================"

# ---------- Paths ----------
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

P1_REF="data/prrsv1/reference_clean.fasta"
P2_REF="data/prrsv2/reference_clean.fasta"
P1_FULL_BAK="scratch/reference_clean.prrsv1.full.bak"
P2_FULL_BAK="scratch/reference_clean.prrsv2.full.bak"

mkdir -p scratch validation

# ---------- Cleanup trap ----------
cleanup() {
    echo ""
    echo "[cleanup] Restoring full reference sets..."
    if [ -f "$P1_FULL_BAK" ]; then
        cp "$P1_FULL_BAK" "$P1_REF"
        makeblastdb -in "$P1_REF" -dbtype nucl -out data/prrsv1/reference_db > /dev/null 2>&1
        echo "  PRRSV-1 restored: $(grep -c '^>' "$P1_REF") sequences"
    fi
    if [ -f "$P2_FULL_BAK" ]; then
        cp "$P2_FULL_BAK" "$P2_REF"
        makeblastdb -in "$P2_REF" -dbtype nucl -out data/prrsv2/reference_db > /dev/null 2>&1
        echo "  PRRSV-2 restored: $(grep -c '^>' "$P2_REF") sequences"
    fi
    echo "[cleanup] Done at $(date)"
}
trap cleanup EXIT

# ---------- Step 0: Ensure references are at full size ----------
echo ""
echo "[setup] Verifying reference sets..."

# PRRSV-2: expect 
PRRSV2_EXPECT=1123
p2=$(grep -c '^>' "$P2_REF" 2>/dev/null || echo 0)
if [ "$p2" -ne $PRRSV2_EXPECT ]; then
    echo "[setup] PRRSV-2 has $p2 seqs, expected $PRRSV2_EXPECT. Trying git..."
    if git cat-file -e HEAD:data/prrsv2/reference_clean.fasta 2>/dev/null; then
        cand=$(git show HEAD:data/prrsv2/reference_clean.fasta | grep -c '^>')
        if [ "$cand" -eq $PRRSV2_EXPECT ]; then
            git show HEAD:data/prrsv2/reference_clean.fasta > "$P2_REF"
            p2=$PRRSV2_EXPECT
            echo "[setup] PRRSV-2 restored from git ($p2 sequences)"
        fi
    fi
fi

# PRRSV-1: expect 955
p1=$(grep -c '^>' "$P1_REF" 2>/dev/null || echo 0)
if [ "$p1" -ne 955 ]; then
    echo "[setup] PRRSV-1 has $p1 seqs, expected 955. Trying git..."
    if git cat-file -e HEAD:data/prrsv1/reference_clean.fasta 2>/dev/null; then
        cand=$(git show HEAD:data/prrsv1/reference_clean.fasta | grep -c '^>')
        if [ "$cand" -eq 955 ]; then
            git show HEAD:data/prrsv1/reference_clean.fasta > "$P1_REF"
            p1=955
            echo "[setup] PRRSV-1 restored from git ($p1 sequences)"
        fi
    fi

    if [ "$p1" -ne 955 ]; then
        echo "[setup] Regenerating PRRSV-1 from source..."
        [ -f scratch/fetched_sequences.fasta ] && cp -f scratch/fetched_sequences.fasta data/prrsv1/
        [ -f scratch/tree_tips_metadata.tsv ]  && cp -f scratch/tree_tips_metadata.tsv  data/prrsv1/
        [ -f scratch/lelystad_orf5.fasta ]     && cp -f scratch/lelystad_orf5.fasta     data/prrsv1/ 2>/dev/null || true
        [ -f data/outgroups/lelystad_orf5.fasta ] && cp -f data/outgroups/lelystad_orf5.fasta data/prrsv1/ 2>/dev/null || true
        python src/build_prrsv1_reference.py
        p1=$(grep -c '^>' "$P1_REF")
        echo "[setup] After regeneration: $p1 sequences"
    fi
fi

if [ "$p1" -ne 955 ] || [ "$p2" -ne $PRRSV2_EXPECT ]; then
    echo "[setup] FATAL: references not at full size."
    echo "  PRRSV-1: $p1 (expected 955)"
    echo "  PRRSV-2: $p2 (expected $PRRSV2_EXPECT)"
    exit 1
fi

echo "[setup] PRRSV-1: $p1 sequences  OK"
echo "[setup] PRRSV-2: $p2 sequences  OK"

# One-time full-reference backups
cp "$P1_REF" "$P1_FULL_BAK"
cp "$P2_REF" "$P2_FULL_BAK"
echo "[setup] Full-reference backups saved."

# Rebuild both BLAST DBs from the confirmed-full references
makeblastdb -in "$P1_REF" -dbtype nucl -out data/prrsv1/reference_db > /dev/null 2>&1
makeblastdb -in "$P2_REF" -dbtype nucl -out data/prrsv2/reference_db > /dev/null 2>&1

# ---------- Validation function ----------
run_validation() {
    local species="$1"
    local mode="$2"
    local hold_out="$3"
    local tag="$4"

    local ref_fasta="data/$species/reference_clean.fasta"
    local ref_db="data/$species/reference_db"
    local full_bak="scratch/reference_clean.$species.full.bak"

    echo ""
    echo "================================================================"
    echo "  Validation: $species / $mode"
    echo "  Output:     validation/$tag"
    echo "================================================================"

    # 0. Ensure we start from the full reference
    cp "$full_bak" "$ref_fasta"
    makeblastdb -in "$ref_fasta" -dbtype nucl -out "$ref_db" > /dev/null 2>&1
    echo "[0/5] Starting from full $species reference ($(grep -c '^>' "$ref_fasta") seqs)"

    # 1. Split
    echo "[1/5] Running split_ref.py"
    if [ -n "$hold_out" ]; then
        python scripts/split_ref.py --species "$species" --hold-out "$hold_out" || return 1
    else
        local n_test=50
        [ "$species" = "prrsv2" ] && n_test=100
        python scripts/split_ref.py --species "$species" --n-test "$n_test" || return 1
    fi

    # 2. Swap in training set
    echo "[2/5] Swapping in training set"
    cp scratch/ref_train.fasta "$ref_fasta"
    echo "      reference now has $(grep -c '^>' "$ref_fasta") sequences"

    # 3. Rebuild BLAST DB
    echo "[3/5] Rebuilding BLAST DB"
    makeblastdb -in "$ref_fasta" -dbtype nucl -out "$ref_db" > /dev/null 2>&1

    # 4. Run classifier
    echo "[4/5] Running classifier"
    (cd classifier && ./target/release/prrsifier \
        -i ../scratch/ref_test.fasta \
        -o ../scratch/ref_test_predictions.tsv \
        -d ../data \
        --max-distance 0.075 \
        --min-confidence 0.10) || { echo "[ERROR] classifier failed"; return 1; }

    # 5. Score and save
    echo "[5/5] Scoring"
    if [ -n "$hold_out" ]; then
        python scripts/score_validation.py --hold-out "$hold_out"
    else
        python scripts/score_validation.py
    fi

    mkdir -p "validation/$tag"
    cp scratch/ref_test_predictions.tsv "validation/$tag/predictions.tsv"
    cp scratch/ref_test_truth.tsv       "validation/$tag/truth.tsv"
    cp scratch/ref_train.fasta          "validation/$tag/train.fasta"
    cp scratch/ref_test.fasta           "validation/$tag/test.fasta"

    # Restore this species' full reference
    cp "$full_bak" "$ref_fasta"
    makeblastdb -in "$ref_fasta" -dbtype nucl -out "$ref_db" > /dev/null 2>&1
    echo "[restore] $species reference restored to $(grep -c '^>' "$ref_fasta") sequences"

    return 0
}

# ---------- Run all four validations ----------
run_validation "prrsv1" "easy"    ""             "prrsv1_easy_mode"
run_validation "prrsv1" "holdout" "L1.1A,L1.5"   "prrsv1_holdout_L1.1A_L1.5"
run_validation "prrsv2" "easy"    ""             "prrsv2_easy_mode"
run_validation "prrsv2" "holdout" "L1A,L8A"      "prrsv2_holdout_L1A_L8A"
run_validation "prrsv2" "holdout" "L1H,L1K"      "prrsv2_holdout_L1H_L1K"


echo ""
echo "================================================================"
echo "  All validations complete"
echo "  Finished: $(date)"
echo "  Log:      $LOG"
echo "  Results:  validation/"
echo "================================================================"