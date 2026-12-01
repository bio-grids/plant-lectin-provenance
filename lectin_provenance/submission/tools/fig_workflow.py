"""Supplementary Figure S1: study workflow with the unit counts reported in the manuscript (pubstyle)."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "figure_style"))
import pubstyle as ps

ps.apply()
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OI = ps.OI
fig, ax = plt.subplots(figsize=(ps.W2, 3.5))
ax.set_xlim(0, 94); ax.set_ylim(0, 52); ax.axis("off")
cols = [OI["blue"], OI["sky"], OI["green"], OI["orange"], OI["vermillion"]]
stages = [
    ("1 Provenance", ["46 indexed records", "44 eligible records", "29 papers audited", "22 lectin dossiers", "tier · R/P axes · grade"], "Sections 2.2–2.3"),
    ("2 Sequences", ["745 reference entries", "5 family phylogenies", "50 sources, 150 queries", "1,200 peptide fragments", "6 engines, S0/S2/S3"], "Sections 2.4–2.5"),
    ("3 Proteomics", ["15 candidate sequences", "tryptic digestion", "uniqueness vs 745", "12 proteome backgrounds", "±10 ppm collisions"], "Section 2.6"),
    ("4 Structures", ["70 structure pairs", "50 evaluable pockets", "39 primary, 11 secondary", "9 anchor CRDs", "Cα, χ1, contacts"], "Sections 2.7–2.8"),
    ("5 Prioritisation", ["5-criterion rubric", "Dirichlet weights", "48 × 10,000 draws", "480,000 Monte Carlo draws", "3 axes, priority"], "Section 2.9"),
]
w, gap = 16.6, 2.5
for i, (head, items, sec) in enumerate(stages):
    x = i * (w + gap) + 0.5
    ax.add_patch(FancyBboxPatch((x, 40), w, 9, boxstyle="round,pad=0.2,rounding_size=1.2", fc=cols[i], ec="none"))
    ax.text(x + w / 2, 44.5, head, ha="center", va="center", color="white", fontweight="bold", fontsize=5.8)
    for j, t in enumerate(items):
        y = 34 - j * 6.6
        ax.add_patch(FancyBboxPatch((x, y - 2.6), w, 5.4, boxstyle="round,pad=0.15,rounding_size=0.8", fc=ps.lighten(cols[i], 0.82), ec=cols[i], lw=0.5))
        ax.text(x + w / 2, y + 0.1, t, ha="center", va="center", fontsize=5.0)
        if j < len(items) - 1:
            ax.annotate("", (x + w / 2, y - 3.1), (x + w / 2, y - 2.7 - 0.9), arrowprops=dict(arrowstyle="-", color=cols[i], lw=0.6))
    ax.text(x + w / 2, 1.2, sec, ha="center", fontsize=5.8, color=ps.MUTED)
    if i < 4:
        ax.annotate("", (x + w + gap - 0.3, 44.5), (x + w + 0.3, 44.5), arrowprops=dict(arrowstyle="-|>", color=ps.INK, lw=0.7))
ax.text(0.5, 51.2, "Question: can a bioassayed lectin preparation be linked to a sequence and a structure, and how reliable are the computational bridges?", fontsize=6.8, va="bottom")
ps.save(fig, ROOT / "lectin_provenance/figures/supplementary", "Figure_S1_study_workflow")
