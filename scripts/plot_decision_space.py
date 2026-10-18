#!/usr/bin/env python3
"""
Generate publication Figure 2: Two-tier Decision Space (d1 vs Confidence).
"""
import csv
import matplotlib.pyplot as plt
import numpy as np


def load_run(run_name, holdout):
    truth = {}
    with open(f"validation/{run_name}/truth.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            truth[r["accession"]] = r["lineage"]

    pts = []
    with open(f"validation/{run_name}/predictions.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc = r["query_id"]
            actual = truth.get(acc, "")
            pts.append(
                {
                    "d1": float(r["nearest_dist"]),
                    "conf": float(r["confidence"]),
                    "is_held": actual in holdout,
                }
            )
    return pts


fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)

runs = [
    ("PRRSV-1 (Held-out: L1.1A, L1.5)", "prrsv1_holdout_L1.1A_L1.5", {"L1.1A", "L1.5"}),
    ("PRRSV-2 (Held-out: L1A, L8A)", "prrsv2_holdout_L1A_L8A", {"L1A", "L8A"}),
]

for ax, (title, run_name, holdout) in zip(axes, runs):
    pts = load_run(run_name, holdout)
    known = [p for p in pts if not p["is_held"]]
    held = [p for p in pts if p["is_held"]]

    ax.scatter(
        [p["d1"] for p in known],
        [p["conf"] for p in known],
        c="#1b9e77",
        alpha=0.7,
        edgecolors="none",
        s=35,
        label=f"Known Lineages (n={len(known)})",
    )
    ax.scatter(
        [p["d1"] for p in held],
        [p["conf"] for p in held],
        c="#d95f02",
        alpha=0.6,
        edgecolors="none",
        s=35,
        label=f"Held-out Clades (n={len(held)})",
    )

    # Decision boundaries
    ax.axvline(
        0.075,
        color="black",
        linestyle="--",
        linewidth=1.2,
        label=r"$d_{\max} = 0.075$",
    )
    ax.axhline(
        0.10,
        color="blue",
        linestyle=":",
        linewidth=1.2,
        label=r"$\tau_{\min} = 0.10$",
    )

    # Shading regions
    ax.axvspan(0.075, 0.20, color="#d95f02", alpha=0.08)
    ax.axhspan(0.00, 0.10, color="#7570b3", alpha=0.08)

    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlabel("Nearest Patristic Distance ($d_1$)", fontsize=10)
    ax.set_xlim(-0.005, 0.18)
    ax.set_ylim(-0.05, 5.0)
    ax.grid(True, linestyle="--", alpha=0.3)

axes[0].set_ylabel(
    r"Lineage Margin Confidence $\left(\frac{d_2 - d_1}{d_1}\right)$",
    fontsize=10,
)
axes[0].legend(loc="upper right", frameon=True, fontsize=8)
axes[1].legend(loc="upper right", frameon=True, fontsize=8)

plt.tight_layout()
plt.savefig("validation/figure2_decision_space.png", dpi=300)
plt.savefig("validation/figure2_decision_space.pdf")
print("Saved validation/figure2_decision_space.png and .pdf")