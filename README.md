# prrsifier

[![CI](https://github.com/propenster/prrsifier/actions/workflows/ci.yml/badge.svg)](https://github.com/propenster/prrsifier/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/github/1414751807.svg)](https://doi.org/10.5281/zenodo.24798864)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Docker Hub](https://img.shields.io/docker/v/propenster/prrsifier?label=Docker&sort=semver)](https://hub.docker.com/r/propenster/prrsifier)

**PRRSV ORF5 Evolutionary Lineage Classification with Patristic Distance Novelty Detection**

An open-source, self-hosted, retraining-free command-line tool for classifying both **PRRSV-1** (*Betaarterivirus europensis*) and **PRRSV-2** (*Betaarterivirus americense*) ORF5 sequences into standardized global evolutionary lineages and sublineages.

---

## Motivation

Porcine reproductive and respiratory syndrome virus (PRRSV) is one of the most economically damaging pathogens in global swine production. Its ORF5 gene — encoding the GP5 envelope glycoprotein — evolves rapidly and serves as the standard marker for molecular epidemiology, outbreak tracing, and vaccine-strain discrimination.

Existing PRRSV classification platforms (Nextclade, ClassLog, PRRS-Loom-Variants, SDRS BLAST) either depend on pre-compiled reference topologies, require retraining statistical/machine-learning models when reference panels expand, are restricted to PRRSV-2, or operate behind proprietary web services. **prrsifier** offers a complementary, transparent, offline-first workflow:

- **Both PRRSV-1 and PRRSV-2** in a single unified CLI via automatic BLASTn species routing.
- **Zero retraining or tree compilation:** add new local variants or emerging sublineages by appending plain FASTA + TSV records and rebuilding the local BLAST index.
- **Two-tier patristic novelty detection:** flags both deeply divergent variants (`d1 > 0.075`) and sister-clade boundary placements (`(d2 - d1) / d1 < 0.10`) while reporting full nearest-reference provenance and biologically coherent parental/sibling fallback clades.
- **Linear-time exact patristic resolution:** resolves nearest and nearest-different-lineage references across the entire inferred tree in `O(|V|)` total time via two-pass rerooting dynamic programming.

---

## How It Works

![Pipeline Architecture](prrsifier_workflow.jpg)

1. **Species routing:** BLASTn compares queries against bundled PRRSV-1 and PRRSV-2 reference databases and routes each query by top bitscore.
2. **De novo alignment & phylogeny:** MAFFT aligns queries together with the curated species reference panel, and FastTree infers an approximate maximum-likelihood tree.
3. **Linear-time patristic distance resolution:** Two-pass rerooting tree DP computes, for every query tip simultaneously in `O(|V|)` time, both:
   - `d1`: patristic distance to the nearest reference tip `r*` (assigning lineage `L(r*)`)
   - `d2`: patristic distance to the nearest reference tip belonging to a **different** lineage (`L(r) != L(r*)`)
4. **Two-tier confidence & novelty gating:**
   - `confidence = (d2 - d1) / d1` (`1.0` if `d1 == 0` or only one lineage is present)
   - **`Novel/Divergent`**: `d1 > max_distance` (default `0.075` substitutions/site)
   - **`Ambiguous/Boundary`**: `d1 <= max_distance` and `confidence < min_confidence` (default `0.10`)
   - **`Classified`**: passes both gates

---

## Stack

| Component | Role |
|---|---|
| **Rust (Edition 2024)** | Pipeline orchestration, Newick parsing, `O(|V|)` two-pass rerooting tree DP, two-tier gating |
| **BLAST+ (2.16.0)** | Species routing against local reference databases |
| **MAFFT (7.526)** | Multiple sequence alignment (`--auto`) |
| **FastTree (2.x)** | Approximate maximum-likelihood tree inference (`-nt`) |
| **Conda / Docker** | Reproducible offline runtime with bundled reference panels |

---

## Usage

### With Docker (recommended)

```bash
docker pull propenster/prrsifier:0.2.0

docker run --rm -v "$PWD:/work" propenster/prrsifier:0.2.0 \
  -i /work/queries.fa \
  -o /work/results.tsv
```

### From source

Requirements: Rust toolchain (`cargo`), `blastn`/`makeblastdb` (BLAST+), `mafft`, and `FastTree` (or `fasttree`) in `PATH`.

```bash
git clone https://github.com/propenster/prrsifier.git
cd prrsifier
make blastdb classifier

./classifier/target/release/prrsifier \
  -i queries.fa \
  -o results.tsv \
  -d data \
  -t 4
```

### CLI Options

```text
-i, --input <FILE>            Input FASTA of query ORF5 sequences
-o, --output <FILE>           Output TSV file (default: output.tsv)
-d, --data-dir <DIR>          Root dir containing prrsv1/ and prrsv2/ (default: data; env: PRRSIFIER_DATA)
-c, --min-confidence <FLOAT>  Minimum relative margin before Ambiguous/Boundary flag (default: 0.10)
    --max-distance <FLOAT>    Maximum patristic distance before Novel/Divergent flag (default: 0.075)
-t, --threads <N>             Threads for BLASTn and MAFFT (default: 1)
    --workdir <DIR>           Keep intermediate alignment and tree files in this directory
```

### Output Format

```text
query_id	species	lineage	nearest_ref	nearest_dist	second_ref	second_dist	confidence	flag
OR293404	prrsv2	L1A	OR293404	0.0	EU756373	0.0135	1.0	Classified
```

| Column | Meaning |
|---|---|
| `query_id` | Query sequence identifier |
| `species` | Assigned species (`prrsv1` or `prrsv2`) |
| `lineage` | Assigned nearest-neighbor lineage/sublineage (e.g., `L1A`, `L8C`, `L1.16`) |
| `nearest_ref` | Accession of the closest reference sequence |
| `nearest_dist` | Patristic distance `d1` to `nearest_ref` (substitutions/site) |
| `second_ref` | Accession of the closest reference belonging to a *different* lineage |
| `second_dist` | Patristic distance `d2` to `second_ref` (substitutions/site) |
| `confidence` | Cross-lineage relative margin `(d2 - d1) / d1` |
| `flag` | `Classified`, `Ambiguous/Boundary`, or `Novel/Divergent` |

---

## Bundled Reference Sets

| Species | Sequences | Clades / Sublineages | Source |
|---|---|---|---|
| **PRRSV-1** | 955 | 25 (L1–L4, L1.1–L1.18, L1.1A–C, L1-unclassified) | Yim-im et al. (2025) |
| **PRRSV-2** | 1,123 | 35 (L1–L11, L1A–L1L, L1C.1–5, L5/L8/L9 sublineages) | Yim-im et al. (2023) & International Nomenclature Consortium |

### Updating References (Zero Retraining)

1. Append new ORF5 FASTA record(s) to `data/<species>/reference_clean.fasta`.
2. Add matching `accession` and `lineage` row(s) to `data/<species>/reference_metadata.tsv`.
3. Rebuild the local BLAST index: `make blastdb`.

---

## Reproducing Manuscript Results

```bash
# Run unit tests (verifying rerooting tree DP against exact DFS)
make test

# Run all 5 validation benchmarks, print Tables 1–3, and regenerate Figure 2
bash scripts/reproduce_manuscript.sh
```

---

## Citation

If **prrsifier** contributes to your work, please cite:

> Olusegun, F. E. (2026). *PRRSifier: An Open-Source, Retraining-Free Classifier for PRRSV ORF5 Lineage Assignment with Patristic Distance Novelty Detection* (v0.2.0). Zenodo. https://doi.org/10.5281/zenodo.24798864

### Key Nomenclature & Related Tools
- Yim-im, W., et al. (2023). Refining PRRSV-2 genetic classification based on global ORF5 sequences. *Microbiology Spectrum*.
- Yim-im, W., et al. (2025). Refining genetic classification of global PRRSV-1 ORF5 sequences. *Veterinary Microbiology*.
- Zeller, M. A., et al. (2024). Rapid PRRSV-2 ORF5 lineage classification with Nextclade. *Frontiers in Veterinary Science*.
- Zeller, M. A., et al. (2023). classLog: Logistic regression for the classification of genetic sequences. *Frontiers in Virology*.
- VanderWaal, K., et al. (2024, 2025). PRRS-Loom fine-scale variant classification. *Frontiers in Virology* / *mSphere*.
- Chandra, S., et al. (2025). Harnessing sequencing data for PRRSV via SDRS BLAST. *Frontiers in Veterinary Science*.

## License

MIT © 2026 Faith Emmanuel Olusegun (`propenster`)
