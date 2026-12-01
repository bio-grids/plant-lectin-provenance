"""Family phylogenies (IQ-TREE2 UFBoot trees) with candidates highlighted."""
import re, matplotlib.pyplot as plt
from Bio import Phylo
from workflows.lectin_common import ROOT, INK, MUTED, TEAL, ORANGE, BLUE, RED, GRID, save_fig, paths

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance")
FAM = [("legume_l_type", "Legume L-type"), ("ricin_b", "Ricin-B"), ("jacalin_related", "Jacalin-related"), ("monocot_gna_like", "Monocot GNA-like"), ("hevein_chitin", "Hevein / chitin-binding")]
TIER = {"L1": TEAL, "L3": ORANGE, "L4": RED}

def layout(tree):
    ys, xs = {}, {}
    leaves = tree.get_terminals()
    for i, l in enumerate(leaves): ys[l] = i
    def depth(c, d=0):
        xs[c] = d
        for k in c.clades: depth(k, d + (k.branch_length or 0))
    depth(tree.root)
    def ypos(c):
        if c.is_terminal(): return ys[c]
        v = [ypos(k) for k in c.clades]; ys[c] = sum(v) / len(v); return ys[c]
    ypos(tree.root); return xs, ys

fig, axes = plt.subplots(2, 3, figsize=(12.4, 10.2), layout="constrained")
n_info = {}
for ax, (slug, title) in zip(axes.ravel(), FAM):
    t = Phylo.read(str(STUDY / f"data/sequences/phylogeny/{slug}.treefile"), "newick"); t.root_at_midpoint()
    xs, ys = layout(t); xmax = max(xs.values())
    def draw(c):
        for k in c.clades:
            ax.plot([xs[c], xs[k]], [ys[k], ys[k]], color="#8a9aa3", lw=.8)
            if not k.is_terminal() and k.confidence is not None and k.confidence >= 90:
                ax.plot(xs[k], ys[k], "o", ms=2.4, color=INK, zorder=3)
            draw(k)
        if c.clades: ax.plot([xs[c], xs[c]], [ys[c.clades[0]], ys[c.clades[-1]]], color="#8a9aa3", lw=.8)
    draw(t.root)
    cand = 0
    for l in t.get_terminals():
        m = re.match(r"CAND_(.+?)_(L\d)_(.+)", l.name or "")
        if m:
            cand += 1; col = TIER[m.group(2)]
            ax.plot(xs[l], ys[l], "o", ms=6, color=col, zorder=4); ax.text(xs[l] + xmax * .02, ys[l], f"{m.group(1)} ({m.group(2)})", va="center", fontsize=7.5, color=col, fontweight="bold")
        else:
            ax.plot(xs[l], ys[l], ".", ms=3, color="#b7c4ca")
    ax.set_ylim(len(t.get_terminals()), -1); ax.set_xlim(-xmax * .02, xmax * 1.45); ax.axis("off")
    ax.set_title(f"{title}  ({len(t.get_terminals())} tips, {cand} candidates)", loc="left", fontsize=9.5, fontweight="bold", color=INK)
    ax.plot([0, xmax * .25], [len(t.get_terminals()) + .5] * 2, color=INK, lw=1.4); ax.text(xmax * .125, len(t.get_terminals()) + 1.7, f"{xmax*.25:.2f} subs/site", ha="center", fontsize=7)
ax = axes[1, 2]; ax.axis("off")
for i, (k, v) in enumerate([(TEAL, "L1 candidate / comparator (sequence + structure)"), (ORANGE, "L3 (unlinked species sequence)"), (RED, "L4"), ("#b7c4ca", "UniLectin3D reference")]):
    ax.plot([0], [-i], "o", color=k, ms=8); ax.text(.08, -i, v, va="center", fontsize=9)
ax.plot([0], [-4.2], "o", color=INK, ms=3); ax.text(.08, -4.2, "internal node with UFBoot ≥ 90", va="center", fontsize=9)
ax.text(0, -6, "Midpoint-rooted IQ-TREE 2 trees (model by BIC,\n1,000 ultrafast bootstraps).", fontsize=8.5, color=MUTED, va="top"); ax.set_xlim(-.05, 1.2); ax.set_ylim(-8, 1)
save_fig(fig, FIG, "fig_06_family_phylogenies")
print("trees ok")
