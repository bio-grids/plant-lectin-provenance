"""Draw three supplementary figures with the shared publication style:
family phylogenies, homologue-filtered recognition, and control-set pocket confidence. Output numbers follow supplement_numbering.json."""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "figure_style"))
import pubstyle as ps

ps.apply()
import matplotlib.pyplot as plt
from Bio import Phylo
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

STUDY = ROOT / "lectin_provenance"
TAB, TAB0 = STUDY / "outputs/article_tables", STUDY / "outputs/tables"
OUT = STUDY / "figures/supplementary"
OI = ps.OI
NUM = json.loads((HERE / "supplement_numbering.json").read_text())["Figure"]
OLD = {"family_phylogenies": 4, "homologue_filtered_recognition": 7, "control_set_pocket_confidence": 5}   # canonical numbers


def name(slug):
    return f"Figure_S{NUM[str(OLD[slug])]}_{slug}"


ENG = {"MMseqs2": OI["blue"], "ESM-2": OI["vermillion"], "Smith–Waterman": OI["green"], "Composition cosine": "#6b7280", "HMM (reference-built)": OI["purple"], "HMM (Pfam)": "#B08D1E"}
INKC = ps.INK


# ------------------------------------------------------------------ phylogenies
def trees():
    FAM = [("legume_l_type", "Legume L-type"), ("ricin_b", "Ricin-B"), ("jacalin_related", "Jacalin-related"), ("monocot_gna_like", "Monocot GNA-like"), ("hevein_chitin", "Hevein / chitin-binding")]
    TIER = {"L1": OI["green"], "L3": OI["orange"], "L4": OI["vermillion"]}
    fig, axes = plt.subplots(2, 3, figsize=(ps.W2, 7.6), gridspec_kw=dict(hspace=0.22, wspace=0.05))

    def layout(tree):
        ys, xs = {}, {}
        for i, l in enumerate(tree.get_terminals()):
            ys[l] = i

        def depth(c, d=0):
            xs[c] = d
            for k in c.clades:
                depth(k, d + (k.branch_length or 0))

        def ypos(c):
            if c.is_terminal():
                return ys[c]
            v = [ypos(k) for k in c.clades]
            ys[c] = sum(v) / len(v)
            return ys[c]

        depth(tree.root)
        ypos(tree.root)
        return xs, ys

    for ax, (slug, title), L in zip(axes.ravel(), FAM, "abcde"):
        t = Phylo.read(str(STUDY / f"data/sequences/phylogeny/{slug}.treefile"), "newick")
        t.root_at_midpoint()
        xs, ys = layout(t)
        xmax = max(xs.values())

        def draw(c):
            for k in c.clades:
                ax.plot([xs[c], xs[k]], [ys[k], ys[k]], color="#8a9aa3", lw=0.5)
                if not k.is_terminal() and k.confidence is not None and k.confidence >= 90:
                    ax.plot(xs[k], ys[k], "o", ms=1.8, color=INKC, zorder=3)
                draw(k)
            if c.clades:
                ax.plot([xs[c], xs[c]], [ys[c.clades[0]], ys[c.clades[-1]]], color="#8a9aa3", lw=0.5)

        draw(t.root)
        nt, cand = len(t.get_terminals()), 0
        for l in t.get_terminals():
            m = re.match(r"CAND_(.+?)_(L\d)_(.+)", l.name or "")
            if m:
                cand += 1
                col = TIER[m.group(2)]
                ax.plot(xs[l], ys[l], "o", ms=4, color=col, zorder=4)
                lab = {"DLLII": "DLL-II"}.get(m.group(1), m.group(1))
                dy = {"TCSL": -0.9, "MCL": 0.9}.get(lab, 0)
                ax.text(xs[l] + xmax * 0.03, ys[l] + dy, lab, va="center", fontsize=5.5, color=col, fontweight="bold")
            else:
                ax.plot(xs[l], ys[l], ".", ms=2, color="#b7c4ca")
        ax.set_ylim(nt + 3, -3)
        ax.set_xlim(-xmax * 0.02, xmax * 1.35)
        ax.axis("off")
        ps.panel(ax, L, 0.0, 1.0)
        ax.text(0.09, 1.0, f"{title}\n{nt} tips, {cand} candidate{'s' if cand != 1 else ''}", transform=ax.transAxes, fontsize=6.5, va="bottom", ha="left", linespacing=1.15)
        ax.plot([0, xmax * 0.25], [nt + 1.5] * 2, color=INKC, lw=0.9)
        ax.text(xmax * 0.125, nt + 2.8, f"{xmax * 0.25:.2f} subs/site", ha="center", va="top", fontsize=5.2)
    ax = axes[1, 2]
    ax.axis("off")
    h = [Line2D([], [], marker="o", ls="", color=OI["green"], ms=5, label="L1 candidate or comparator (sequence and structure)"),
         Line2D([], [], marker="o", ls="", color=OI["orange"], ms=5, label="L3 (unlinked species sequence)"),
         Line2D([], [], marker=".", ls="", color="#b7c4ca", ms=5, label="UniLectin3D reference sequence"),
         Line2D([], [], marker="o", ls="", color=INKC, ms=3, label="internal node with UFBoot ≥ 90")]
    ax.legend(handles=h, loc="center left", fontsize=6.2, frameon=True, edgecolor=ps.GRID, title="Midpoint-rooted IQ-TREE 2 trees\n(model by BIC, 1,000 ultrafast bootstraps)", title_fontsize=6.2, alignment="left")
    ps.save(fig, OUT, name("family_phylogenies"))


# ------------------------------------------------------------------ homologue-filtered recognition
def homologue():
    B = pd.read_csv(TAB / "homologue_filtered_blinded.csv")
    SW = pd.read_csv(TAB / "homologue_filtered_sweep.csv")
    SH = pd.read_csv(TAB / "shuffled_peptide_controls.csv").rename(columns={"auroc_shuffled": "auroc"})
    fig = plt.figure(figsize=(ps.W2, 3.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.34], width_ratios=[1.15, 1.15, 1], hspace=0.62, wspace=0.34, left=0.07, right=0.99, top=0.9, bottom=0.03)
    a = fig.add_subplot(gs[0, 0])
    x, w = np.arange(3), 0.13
    for j, e in enumerate(ENG):
        v = [B[(B.scenario == s) & (B.engine == e)].iloc[0] for s in ("S0", "S2", "S3")]
        a.bar(x + (j - 2.5) * w, [t.auroc for t in v], w, color=ENG[e], edgecolor="white", lw=0.3, yerr=[[t.auroc - t.lo for t in v], [t.hi - t.auroc for t in v]], error_kw=dict(lw=0.5, capsize=1))
    a.axhline(0.5, color=INKC, ls=":", lw=0.7)
    a.set_xticks(x, ["S0\nexisting", "S2\nhomologues\nremoved", "S3\ndomains\nremoved"], fontsize=6)
    a.set_ylim(0.3, 1.05)
    a.set_ylabel("AUROC (150 blinded queries)")
    ps.panel(a, "a", -0.2, 1.06)
    a.set_title("Filtering the reference", loc="left", x=0.0, y=1.0, pad=4, fontsize=6.8)
    b = fig.add_subplot(gs[0, 1])
    c = fig.add_subplot(gs[0, 2])
    for e in ["MMseqs2", "Smith–Waterman", "HMM (reference-built)", "Composition cosine"]:
        for sc, ls in (("S0", "-"), ("S3", "--")):
            g = SW[(SW.scenario == sc) & (SW.engine == e)].sort_values("length")
            b.plot(range(len(g)), g.auroc, ls, color=ENG[e], marker="o", ms=2.2, lw=1)
        g = SH[SH.engine == e].sort_values("length")
        c.plot(range(len(g)), g.auroc, "-", color=ENG[e], marker="s", ms=2.2, lw=1)
    for ax_, ttl, yl, L in ((b, "Peptide sweep by scenario", "AUROC", "b"), (c, "Shuffled-peptide controls", "AUROC of shuffled peptides", "c")):
        ax_.axhline(0.5, color=INKC, ls=":", lw=0.7)
        ax_.set_xticks(range(8), [8, 10, 12, 15, 20, 25, 35, 50], fontsize=6)
        ax_.set_xlabel("Peptide length (aa)")
        ax_.set_ylabel(yl)
        ps.grid(ax_, "both")
        ps.panel(ax_, L, -0.2, 1.06)
        ax_.set_title(ttl, loc="left", x=0.0, y=1.0, pad=4, fontsize=6.8)
    c.set_ylim(0.3, 1.0)
    for i, (ttl, handles, nc) in enumerate((
            ("Engine", [Patch(color=ENG[e], label=e) for e in ENG], 2),
            ("Line style (panel b)", [Line2D([], [], color=INKC, lw=1, label="S0, existing reference"), Line2D([], [], color=INKC, lw=1, ls="--", label="S3, domains removed")], 1),
            ("Engine (panel c)", [Line2D([], [], color=ENG[e], marker="s", ms=3, lw=1, label=e) for e in ["Smith–Waterman", "HMM (reference-built)", "Composition cosine", "MMseqs2"]], 2))):
        lax = fig.add_subplot(gs[1, i])
        lax.axis("off")
        lax.legend(handles=handles, loc="center", ncols=nc, fontsize=5.8, frameon=True, edgecolor=ps.GRID, title=ttl, title_fontsize=5.8, columnspacing=1.0, handlelength=1.6)
    ps.save(fig, OUT, name("homologue_filtered_recognition"))


# ------------------------------------------------------------------ control-set pocket confidence
def pocket():
    from scipy.stats import spearmanr  # noqa: F401
    h = pd.read_csv(TAB0 / "heldout_af2_pocket_control_contact_mapping.csv")
    ev = h[h.pocket_evaluable]
    fams = sorted(h.fold_family.unique())
    cm = dict(zip(fams, [OI["blue"], OI["vermillion"], OI["green"], OI["purple"], OI["orange"]]))
    fig = plt.figure(figsize=(ps.W2, 3.7))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.2], hspace=0.5, wspace=0.42, left=0.07, right=0.99, top=0.92, bottom=0.03)
    a = fig.add_subplot(gs[0, 0])
    for f in fams:
        s = ev[ev.fold_family == f]
        a.scatter(s.mean_pocket_plddt, s.pocket_ca_rmsd_global_sup_A, color=cm[f], s=18, edgecolor="white", lw=0.4)
    offs = {"3C9Z": (-12, -11), "1M2T": (-8, 7), "1ABR": (-10, -14), "9C4I": (9, 6), "4U36": (11, -12), "2UVO": (7, 4), "5T5L": (-16, 5), "3DZW": (-3, 7), "1EN2": (5, 3)}
    for r in ev.itertuples():
        a.annotate(r.pdb_id, (r.mean_pocket_plddt, r.pocket_ca_rmsd_global_sup_A), fontsize=5, xytext=offs.get(r.pdb_id, (3, 3)), textcoords="offset points", arrowprops=dict(arrowstyle="-", color="#9aaab2", lw=0.4))
    a.axhline(1.5, color=INKC, ls="--", lw=0.7)
    a.set_xlabel("Mean pocket pLDDT")
    a.set_ylabel("Pocket Cα deviation (Å)")
    ps.grid(a, "both")
    ps.panel(a, "a", -0.2, 1.06)
    a.set_title("Pocket accuracy versus confidence", loc="left", x=0, pad=4, fontsize=6.8)
    b = fig.add_subplot(gs[0, 1])
    b.scatter(h.mean_global_plddt, h.global_ca_rmsd_A, c=[cm[f] for f in h.fold_family], s=18, edgecolor="white", lw=0.4)
    b.set_yscale("log")
    b.axhline(2.0, color=INKC, ls="--", lw=0.7)
    b.set_xlabel("Mean global pLDDT")
    b.set_ylabel("Global Cα RMSD (Å, log)")
    off2 = {"5D5G": (-22, 4), "5T1X": (4, 4)}
    for r in h[h.global_ca_rmsd_A > 3].itertuples():
        b.annotate(r.pdb_id, (r.mean_global_plddt, r.global_ca_rmsd_A), fontsize=5, xytext=off2.get(r.pdb_id, (4, 4)), textcoords="offset points")
    ps.grid(b, "both")
    ps.panel(b, "b", -0.2, 1.06)
    b.set_title("Global fold accuracy (all 18)", loc="left", x=0, pad=4, fontsize=6.8)
    c = fig.add_subplot(gs[0, 2])
    cats = h.groupby(["stratum", "fold_family"]).size().unstack(fill_value=0)
    nice = {"holo_carb_evaluable": "Carbohydrate holo\n(9 evaluable,\n1 unmapped)", "apo_no_ligand": "Apo,\nno ligand", "non_carb_ligand_only": "Non-carbohydrate\nligand only", "apo_metal_shell_only": "Apo,\nmetal shell only"}
    order_s = ["holo_carb_evaluable", "non_carb_ligand_only", "apo_no_ligand", "apo_metal_shell_only"]
    left = np.zeros(len(order_s))
    for f in fams:
        v = np.array([cats.loc[st, f] if f in cats.columns else 0 for st in order_s])
        c.barh(range(len(order_s)), v, left=left, color=cm[f], edgecolor="white", lw=0.3)
        left += v
    c.set_yticks(range(len(order_s)), [nice[x] for x in order_s], fontsize=5.5)
    c.invert_yaxis()
    c.set_xlabel("Held-out structures")
    for i, tot in enumerate(left):
        c.text(tot + 0.15, i, f"{int(tot)}", va="center", fontsize=6)
    c.set_xlim(0, 12)
    ps.panel(c, "c", -0.45, 1.06)
    c.set_title("Why 9 of 18 are evaluable", loc="left", x=0, pad=4, fontsize=6.8)
    lax = fig.add_subplot(gs[1, :])
    lax.axis("off")
    lax.legend(handles=[Patch(color=cm[f], label=f) for f in fams], loc="center", ncols=5, fontsize=6.2, frameon=True, edgecolor=INKC, fancybox=False, title="Fold family (all panels)", title_fontsize=6.2, columnspacing=1.8)
    ps.save(fig, OUT, name("control_set_pocket_confidence"))


if __name__ == "__main__":
    for f in (trees, homologue, pocket):
        f()
        print("ok", f.__name__)
