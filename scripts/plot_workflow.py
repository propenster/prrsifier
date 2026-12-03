#!/usr/bin/env python3
"""
Generate publication-quality PRRSifier workflow diagram (Figure 1)
as both high-res JPEG (for README) and vector PDF (for LaTeX manuscript).
"""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

fig, ax = plt.subplots(figsize=(14.5, 2.75))
ax.set_xlim(0, 14.5)
ax.set_ylim(0, 2.75)
ax.axis("off")

FONT = "DejaVu Sans"


def draw_box(x, y, w, h, fc, ec, lw=1.4, r=0.22, zorder=2):
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.0,rounding_size={r}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        zorder=zorder,
    )
    ax.add_patch(box)


def draw_arrow(x1, y1, x2, y2, color="#4a5568", lw=1.5, zorder=4):
    arr = FancyArrowPatch(
        (x1, y1),
        (x2, y2),
        arrowstyle="-|>,head_length=6.5,head_width=3.8",
        color=color,
        linewidth=lw,
        mutation_scale=1.0,
        zorder=zorder,
    )
    ax.add_patch(arr)


# 1. Input box (warm amber)
draw_box(0.15, 0.72, 1.55, 1.26, fc="#fff3cc", ec="#d4a017", lw=1.5, r=0.18)
ax.text(0.925, 1.62, "queries.fa", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#1a202c", family=FONT)
ax.text(0.925, 1.28, "Query ORF5 FASTA", ha="center", va="center", fontsize=8.3, color="#374151", family=FONT)
ax.text(0.925, 1.00, "(PRRSV-1 / PRRSV-2)", ha="center", va="center", fontsize=8.0, color="#4b5563", family=FONT)

# 2. Outer PRRSifier container
draw_box(2.05, 0.14, 10.12, 2.48, fc="#f8fafc", ec="#475569", lw=1.6, r=0.35, zorder=1)
ax.text(7.11, 2.40, "PRRSifier", ha="center", va="center", fontsize=11.5, fontweight="bold", color="#0f172a", family=FONT, zorder=3)

# 3. Five internal stages
stages = [
    (2.28, 1.62, "1. BLASTn", ["Species Routing", "PRRSV-1 vs PRRSV-2", "Bitscore Ranking"], False),
    (4.15, 1.62, "2. MAFFT", ["De Novo Alignment", "Queries + curated", "clean references"], False),
    (6.02, 1.62, "3. FastTree", ["ML Phylogeny", "Fast nucleotide", "approximate ML"], False),
    (7.89, 1.68, "4. Rerooting DP", ["Patristic Distance", "Two-pass linear O(|V|)", "All-query nearest refs"], False),
]

for x, w, title, lines, _ in stages:
    draw_box(x, 0.34, w, 1.84, fc="#e8f1fe", ec="#5b84d4", lw=1.3, r=0.22, zorder=2)
    ax.text(x + w / 2, 1.68, title, ha="center", va="center", fontsize=9.8, fontweight="bold", color="#0f172a", family=FONT, zorder=3)
    ys = [1.31, 1.01, 0.72]
    for ly, line in zip(ys, lines):
        ax.text(x + w / 2, ly, line, ha="center", va="center", fontsize=8.1, color="#334155", family=FONT, zorder=3)

# Stage 5 (slightly wider, highlighted border)
x5, w5 = 9.82, 2.15
draw_box(x5, 0.34, w5, 1.84, fc="#dcebfb", ec="#2563eb", lw=1.7, r=0.22, zorder=2)
ax.text(x5 + w5 / 2, 1.94, "5. Lineage & Gating", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#0f172a", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 1.64, r"Lineage: Nearest Ref ($d_1$)", ha="center", va="center", fontsize=8.0, color="#1e293b", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 1.40, r"Alt-Lineage Ref ($d_2$)", ha="center", va="center", fontsize=8.0, color="#1e293b", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 1.08, "Two-Tier Decision:", ha="center", va="center", fontsize=8.1, fontweight="bold", color="#0f172a", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 0.85, r"• $d_1 > 0.075 \rightarrow$ Divergent", ha="center", va="center", fontsize=7.8, color="#1e293b", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 0.65, r"• Margin $< 0.10 \rightarrow$ Boundary", ha="center", va="center", fontsize=7.8, color="#1e293b", family=FONT, zorder=3)
ax.text(x5 + w5 / 2, 0.46, r"• Otherwise $\rightarrow$ Classified", ha="center", va="center", fontsize=7.8, color="#1e293b", family=FONT, zorder=3)

# 4. Output box (soft green)
draw_box(12.55, 0.72, 1.80, 1.26, fc="#dcf2d8", ec="#5a9a50", lw=1.5, r=0.18)
ax.text(13.45, 1.62, "results.tsv", ha="center", va="center", fontsize=10.5, fontweight="bold", color="#1a202c", family=FONT)
ax.text(13.45, 1.28, "Query, Species, Lineage", ha="center", va="center", fontsize=8.1, color="#374151", family=FONT)
ax.text(13.45, 1.00, r"$d_1$, $d_2$, Confidence, Flag", ha="center", va="center", fontsize=8.1, color="#374151", family=FONT)

# 5. Arrows
mid_y = 1.30
draw_arrow(1.70, mid_y, 2.28, mid_y)
draw_arrow(3.90, mid_y, 4.15, mid_y)
draw_arrow(5.77, mid_y, 6.02, mid_y)
draw_arrow(7.64, mid_y, 7.89, mid_y)
draw_arrow(9.57, mid_y, 9.82, mid_y)
draw_arrow(12.17, mid_y, 12.55, mid_y)

plt.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
plt.savefig("prrsifier_workflow.jpg", dpi=300, bbox_inches="tight", pad_inches=0.08)
plt.savefig("validation/PRRSifier_workflow.pdf", bbox_inches="tight", pad_inches=0.08)
print("Saved prrsifier_workflow.jpg and validation/PRRSifier_workflow.pdf")
