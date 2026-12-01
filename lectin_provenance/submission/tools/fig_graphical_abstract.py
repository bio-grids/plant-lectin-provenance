"""Graphical abstract (single panel, 2:1) in the shared publication style. Numbers are those reported in the article."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "figure_style"))
import numpy as np
import pubstyle as ps

ps.apply()
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle

OI = ps.OI
INK = ps.INK
C1, C2, C3, C4 = OI["blue"], OI["vermillion"], OI["green"], OI["purple"]
fig = plt.figure(figsize=(7.2, 3.6))
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 200)
ax.set_ylim(0, 100)
ax.set_aspect("equal")
ax.axis("off")


def card(x, col, num, title):
    ax.add_patch(FancyBboxPatch((x, 17), 43, 63, boxstyle="round,pad=0.3,rounding_size=3", fc=ps.lighten(col, 0.9), ec=col, lw=0.9))
    ax.add_patch(Circle((x + 6, 74), 3.6, fc=col, ec="none"))
    ax.text(x + 6, 74, str(num), color="white", ha="center", va="center", fontsize=8.5, fontweight="bold")
    ax.text(x + 12, 74, title, color=col, ha="left", va="center", fontsize=8.2, fontweight="bold")


def arrow(x):
    ax.add_patch(FancyArrowPatch((x, 48), (x + 6.5, 48), arrowstyle="-|>", mutation_scale=9, color=INK, lw=1.2))


# header and footer
ax.text(100, 94.5, "Is the protein we model the protein that was tested?", ha="center", va="center", fontsize=10.5, fontweight="bold", color=INK)
ax.text(100, 88.6, "Molecular provenance of plant lectins: linking bioassays to sequences and structures", ha="center", va="center", fontsize=6.6, color=ps.MUTED)
ax.add_patch(FancyBboxPatch((4, 3), 192, 9.5, boxstyle="round,pad=0.2,rounding_size=2.5", fc=INK, ec="none"))
ax.text(100, 7.8, "A deposited structure does not establish the identity of an assayed preparation", ha="center", va="center", color="white", fontsize=7.4, fontweight="bold")

xs = [4, 54, 104, 154]
for x, col, n, t in zip(xs, (C1, C2, C3, C4), (1, 2, 3, 4), ("Assayed", "Linked?", "Bridged?", "Interpretation")):
    card(x, col, n, t)
for x in (47.3, 97.3, 147.3):
    arrow(x)

# ---- card 1: lectin blob with a bound sugar chain
x0 = xs[0]
cx, cy = x0 + 15.5, 54
for dx, dy, r in ((-3.2, 1.8, 5.8), (3.2, 2.2, 5.8), (0, -3.6, 5.6)):
    ax.add_patch(Circle((cx + dx, cy + dy), r, fc=ps.lighten(C1, 0.35), ec=C1, lw=0.7, alpha=0.95))
ax.plot([cx + 8.5, cx + 14.5], [cy + 1, cy + 1], color=C1, lw=1.6, solid_capstyle="round")
ps.snfg(ax, cx + 17.3, cy + 1, "Gal", r=2.6)
ax.plot([cx + 19.9, cx + 22.2], [cy + 1, cy + 1], color=INK, lw=0.7)
ps.snfg(ax, cx + 24.6, cy + 1, "GlcNAc", r=2.3)
ax.text(x0 + 21.5, 38.6, "16", ha="center", va="center", fontsize=17, fontweight="bold", color=C1)
ax.text(x0 + 21.5, 31.4, "Bangladeshi lectin\npreparations bioassayed", ha="center", va="center", fontsize=6.4, color=INK, linespacing=1.25)
ax.text(x0 + 21.5, 22.3, "sequence and structure\nassumed from the species", ha="center", va="center", fontsize=5.8, color=ps.MUTED, style="italic", linespacing=1.2)

# ---- card 2: broken link
x0 = xs[1]
for (lx, ly) in ((x0 + 10, 56), (x0 + 24, 56)):
    ax.add_patch(FancyBboxPatch((lx, ly - 3.4), 9, 6.8, boxstyle="round,pad=0.2,rounding_size=3.2", fc="white", ec=C2, lw=1.6))
ax.plot([x0 + 19.6, x0 + 23.4], [56, 56], color="white", lw=3)
ax.plot([x0 + 20.4, x0 + 22.6], [58.3, 53.7], color=C2, lw=1.6)
ax.plot([x0 + 22.6, x0 + 20.4], [58.3, 53.7], color=C2, lw=1.6)
ax.text(x0 + 21.5, 43.5, "0 / 16", ha="center", va="center", fontsize=17, fontweight="bold", color=C2)
ax.text(x0 + 21.5, 36.6, "linked to a database sequence\nby peptide-level evidence", ha="center", va="center", fontsize=6.4, color=INK, linespacing=1.25)
ax.text(x0 + 21.5, 27.4, "13 / 16", ha="center", va="center", fontsize=10.5, fontweight="bold", color=C2)
ax.text(x0 + 21.5, 22.2, "no sequence or unlinked", ha="center", va="center", fontsize=6.0, color=INK)

# ---- card 3: three computational checks
x0 = xs[2]
# mini bars (AUROC)
bx, by, bw = x0 + 4.2, 52.0, 3.4
vals = [("HMM", 0.887, C4), ("MMseqs2", 0.789, OI["blue"]), ("ESM-2", 0.752, OI["vermillion"])]
for i, (n, v, c) in enumerate(vals):
    h = (v - 0.5) * 30
    ax.add_patch(Rectangle((bx + i * 4.5, by), bw, h, fc=c, ec="none"))
    ax.text(bx + i * 4.5 + bw / 2, by + h + 0.9, f"{v:.2f}", ha="center", va="bottom", fontsize=4.8, color=INK)
    ax.text(bx + i * 4.5 + bw, by - 1.3, n, ha="right", va="top", fontsize=4.8, color=ps.MUTED, rotation=40, rotation_mode="anchor")
ax.plot([bx - 1, bx + 14], [by, by], color=INK, lw=0.6)
ax.text(x0 + 20, 62.2, "Recognition", ha="left", va="center", fontsize=6.0, fontweight="bold", color=C3)
ax.text(x0 + 20, 55.0, "AUROC, inflated by\nreference homologues;\nweak below ~15 aa", ha="left", va="center", fontsize=5.3, color=INK, linespacing=1.25)
ax.plot([x0 + 3, x0 + 40], [43.8, 43.8], color=ps.GRID, lw=0.8)
# pocket rings
px, py = x0 + 8.5, 35.6
ax.add_patch(Circle((px, py), 4.6, fc="none", ec=OI["sky"], lw=1.6))
ax.add_patch(Circle((px + 1.1, py - 0.7), 4.6, fc="none", ec=C3, lw=1.6))
ps.snfg(ax, px + 0.4, py - 0.2, "Gal", r=1.5)
ax.text(x0 + 16.5, 38.3, "0.44 Å", ha="left", va="center", fontsize=9.5, fontweight="bold", color=C3)
ax.text(x0 + 16.5, 33.3, "median pocket shift,\n50 AlphaFold pockets", ha="left", va="center", fontsize=5.4, color=INK, linespacing=1.2)
ax.plot([x0 + 3, x0 + 40], [27.4, 27.4], color=ps.GRID, lw=0.8)
ax.text(x0 + 6.5, 22.6, "26/29", ha="left", va="center", fontsize=9.5, fontweight="bold", color=C3)
ax.text(x0 + 22, 22.6, "DLL-II peptides\nsequence-unique", ha="left", va="center", fontsize=5.4, color=INK, linespacing=1.2)

# ---- card 4: interpretation
x0 = xs[3]
ax.add_patch(Circle((x0 + 21.5, 56.5), 7.6, fc=C4, ec="none"))
ax.plot([x0 + 17.6, x0 + 20.4, x0 + 26], [56.5, 53.2, 60.3], color="white", lw=2.6, solid_capstyle="round", solid_joinstyle="round")
ax.text(x0 + 21.5, 43.6, "Preparation identity", ha="center", va="center", fontsize=8.2, fontweight="bold", color=C4)
ax.text(x0 + 21.5, 37.6, "Structural availability alone\nleaves assay identity unresolved", ha="center", va="center", fontsize=5.9, color=INK, linespacing=1.25)
ax.plot([x0 + 3, x0 + 40], [31.8, 31.8], color=ps.GRID, lw=0.8)
ax.text(x0 + 21.5, 26.8, "TCSL and MCL recur in\nthe top two across scenarios", ha="center", va="center", fontsize=5.9, color=INK, linespacing=1.25)

out = ROOT / "lectin_provenance/figures/main"
fig.savefig(out / "Graphical_Abstract.pdf")
fig.savefig(out / "Graphical_Abstract.svg")
fig.savefig(out / "Graphical_Abstract.png", dpi=450)
plt.close(fig)
from PIL import Image

im = Image.open(out / "Graphical_Abstract.png").convert("RGB")
im.save(out / "Graphical_Abstract.tiff", compression="tiff_lzw", dpi=(450, 450))
print("ok", im.size)
