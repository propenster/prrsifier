#!/usr/bin/env bash
set -euo pipefail

# Create subdirs
mkdir -p data/prrsv2 data/prrsv1

# ---------------- PRRSV-2 (Yim-im & Zhang 2023) ----------------
BASE2="https://raw.githubusercontent.com/nextstrain/nextclade_data/master/data/community/isuvdl/mazeller/prrsv2/orf5/yimim2023"
cd data/prrsv2
for f in reference.fasta sequences.fasta tree.json genome_annotation.gff3 pathogen.json README.md; do
    echo "PRRSV-2  <- $f"
    curl -fsSL -O "$BASE2/$f"
done
cd ../..

# ---------------- PRRSV-1 (Yim-im & Zhang 2025) ----------------
BASE1="https://raw.githubusercontent.com/nextstrain/nextclade_data/master/data/community/isuvdl/mazeller/prrsv1/orf5/yimim2025"
cd data/prrsv1
for f in lelystad_orf5.fasta sequences.fasta tree.json pathogen.json README.md; do
    echo "PRRSV-1  <- $f"
    curl -fsSL -O "$BASE1/$f"
done
cd ../..

echo
echo "=== Downloads complete ==="
ls -la data/prrsv2/
echo
ls -la data/prrsv1/