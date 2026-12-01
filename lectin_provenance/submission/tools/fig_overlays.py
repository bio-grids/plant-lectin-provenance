"""Main Figure 6: crystal vs AlphaFold DB pocket overlays (PyMOL renders from render_afdb_overlays.py), pubstyle layout."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "figure_style"))
import pubstyle as ps

ps.apply()
import matplotlib.image as mi
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

STUDY = ROOT / "lectin_provenance"
T = STUDY / "outputs/article_figures/pocket_renderings"
d = pd.read_csv(STUDY / "outputs/article_tables/pocket_benchmark_results.csv").set_index("pdb_id")
l1 = pd.read_csv(STUDY / "outputs/tables/l1_crystal_vs_af2_contact_mapping.csv").set_index("pdb_id")
d = pd.concat([d, l1.loc[["3UJQ"]]])
items = [("3QLQ", "Low-deviation pocket"), ("1M2T", "Near-median pocket"), ("4B16", "Confident but displaced"), ("1EN2", "Low-confidence pocket"), ("3UJQ", "DLL-II galactose site")]
fig, axs = plt.subplots(2, 3, figsize=(ps.W2, 4.9), gridspec_kw=dict(hspace=0.28, wspace=0.04))
for a, (pid, lab), L in zip(axs.flat, items, "abcde"):
    a.imshow(mi.imread(T / f"{pid}.png"))
    a.axis("off")
    r = d.loc[pid]
    ps.panel(a, L, -0.0, 1.0)
    a.text(0.08, 1.0, f"{pid}: {lab}", transform=a.transAxes, fontsize=7, va="bottom", ha="left")
    cr = "n/a" if pd.isna(r.get("contact_recovery")) else f"{r.contact_recovery:.0%}"
    a.text(0.5, -0.02, f"{r.fold_family}\nCα {r.pocket_ca_rmsd_global_sup_A:.2f} Å · heavy atom {r.pocket_heavy_atom_rmsd_A:.2f} Å\npLDDT {r.mean_pocket_plddt:.1f} · contacts recovered {cr}",
           transform=a.transAxes, ha="center", va="top", fontsize=5.8, color=ps.MUTED)
ax = axs.flat[5]
ax.axis("off")
h = [Line2D([], [], color="#b9cbd6", lw=4, label="crystal chain"), Line2D([], [], color="#0053d6", lw=4, label="AlphaFold DB (pLDDT colour; blue high)"),
     Line2D([], [], color="#172d3c", lw=4, label="crystal pocket residues"), Line2D([], [], color="#b65327", lw=4, label="model pocket residues"),
     Line2D([], [], color=ps.OI["green"], lw=4, label="bound carbohydrate")]
fig.legend(handles=h, loc="lower center", bbox_to_anchor=(0.5, -0.05), ncols=3, fontsize=6.5, frameon=False)
ps.save(fig, STUDY / "figures/main", "Figure_06_pocket_overlays")
