"""Compose the four PyMOL overlays with annotations from the pocket benchmark table."""
import pandas as pd, matplotlib.pyplot as plt, matplotlib.image as mi
from matplotlib.lines import Line2D
from workflows.lectin_common import ROOT, INK, MUTED, TEAL, ORANGE, panel, paths, save_fig
FIG, TAB = paths("lectin_provenance"); T = FIG / "pocket_renderings"
d = pd.read_csv(TAB / "pocket_benchmark_results.csv").set_index("pdb_id")
l1 = pd.read_csv(ROOT / "lectin_provenance/outputs/tables/l1_crystal_vs_af2_contact_mapping.csv").set_index("pdb_id"); d = pd.concat([d, l1.loc[["3UJQ"]]])      # DLL-II candidate structure (not part of the 50-pocket benchmark)
items = [("3QLQ", "Best case (concanavalin A)"), ("1M2T", "Median"), ("4B16", "Confident but displaced"), ("1EN2", "Low-confidence pocket"), ("3UJQ", "DLL-II galactose site")]
fig, ax = plt.subplots(1, 5, figsize=(18, 4.6), layout="constrained")
for a, (pid, lab), L in zip(ax, items, "ABCDE"):
    a.imshow(mi.imread(T / f"{pid}.png")); a.axis("off"); r = d.loc[pid]
    a.set_title(f"{L}   {pid}: {lab}", loc="left", fontsize=10, fontweight="bold")
    a.text(.5, -.03, f"{r.fold_family}; pocket Cα {r.pocket_ca_rmsd_global_sup_A:.2f} Å, heavy atom {r.pocket_heavy_atom_rmsd_A:.2f} Å\npocket pLDDT {r.mean_pocket_plddt:.1f}; contacts recovered " + ("n/a" if pd.isna(r.get("contact_recovery")) else f"{r.contact_recovery:.0%}"), transform=a.transAxes, ha="center", va="top", fontsize=8, color=MUTED)
h = [Line2D([], [], color="#b9cbd6", lw=4, label="crystal chain"), Line2D([], [], color="#0053d6", lw=4, label="AlphaFold DB (pLDDT colour; blue high)"), Line2D([], [], color="#172d3c", lw=4, label="crystal pocket residues"), Line2D([], [], color=ORANGE, lw=4, label="model pocket residues"), Line2D([], [], color=TEAL, lw=4, label="bound carbohydrate")]
fig.legend(handles=h, loc="outside lower center", ncol=5, fontsize=8.5, frameon=False)
save_fig(fig, FIG, "fig_11_afdb_pocket_overlays")
