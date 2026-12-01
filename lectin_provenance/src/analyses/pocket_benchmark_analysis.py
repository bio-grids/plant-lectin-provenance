"""Summaries and figure for the expanded AlphaFold DB pocket benchmark."""
import json, numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import spearmanr
from workflows.lectin_common import ROOT, INK, MUTED, BLUE, ORANGE, TEAL, PURPLE, GOLD, RED, CATEGORICAL, panel, paths, save_fig, save_table, dump_numbers, boot_ci

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance")
d = pd.read_csv(TAB / "pocket_benchmark_results.csv")
sel = pd.read_csv(TAB / "pocket_benchmark_selected.csv")
d = d.merge(sel[["pdb_id", "protein_name", "species", "cluster40", "cluster70", "cluster70_representative", "resolution_A"]], on="pdb_id", how="left")
audit = pd.read_csv(TAB / "pocket_role_audit.csv")[["pdb_id", "stratum", "role", "cluster40_all50"]].rename(columns={"stratum": "role_stratum"})    # from pocket_role_audit.py (run first)
d = d.merge(audit, on="pdb_id", how="left")
e = d[d.pocket_evaluable & d.pocket_ca_rmsd_global_sup_A.notna()].copy()
e["rmsd"] = e.pocket_ca_rmsd_global_sup_A
e["clean_map"] = e.mapping_coverage_pct >= 90
e["band"] = pd.cut(e.mean_pocket_plddt, [0, 70, 90, 101], labels=["< 70", "70–90", "≥ 90"])
N = {}
def summ(x, label):
    m, lo, hi = boot_ci(x.rmsd.values, n_boot=4000, stat=np.median)
    rg = np.random.default_rng(2026); cl = x.cluster40_all50.values; gs = np.unique(cl); ix = {g: np.where(cl == g)[0] for g in gs}; v = x.rmsd.values
    cb = [np.median(v[np.concatenate([ix[g] for g in rg.choice(gs, len(gs))])]) for _ in range(4000)]
    return {"Subset": label, "n pockets": len(x), "Clusters": len(gs), "Median pocket Cα RMSD (Å)": round(m, 2), "95% bootstrap CI": f"{lo:.2f}–{hi:.2f}", "Cluster-blocked 95% CI": f"{np.percentile(cb, 2.5):.2f}–{np.percentile(cb, 97.5):.2f}",
            "Within 1.5 Å (%)": round(100 * (x.rmsd <= 1.5).mean(), 1), "Median heavy-atom RMSD (Å)": round(x.pocket_heavy_atom_rmsd_A.median(), 2),
            "Median χ1 agreement": round(x.chi1_agree_frac.median(), 2), "Median contact recovery": round(x.contact_recovery.median(), 2),
            "Median ligand clashes": float(x.ligand_clashes.median())}
rows = [summ(e, "All evaluable pockets"), summ(e[e.set == "original_control"], "Original 18-structure control"), summ(e[e.set == "expanded"], "Expanded set"),
        summ(e[e.clean_map], "Mapping coverage ≥ 90%"), summ(e[e.cluster40_representative == True], "40% identity cluster representatives (expanded)"),
        summ(e[e.post_2018_cutoff == True], "Released after the AlphaFold2 cutoff"), summ(e[e.band == "≥ 90"], "Pocket pLDDT ≥ 90"), summ(e[(e.band == "≥ 90") & e.clean_map], "Pocket pLDDT ≥ 90 and mapping ≥ 90%"),
        summ(e[e.role_stratum == "primary"], "Primary: free sugar in a recognition lectin"), summ(e[e.role_stratum == "secondary"], "Secondary: covalent glycan or enzyme-associated")]
save_table(pd.DataFrame(rows), TAB, "pocket_benchmark_summary")
by = e.groupby("fold_family").agg(n=("rmsd", "size"), median=("rmsd", "median"), maximum=("rmsd", "max"), within15=("rmsd", lambda x: (x <= 1.5).mean())).round(2).reset_index()
by.columns = ["Fold family", "n pockets", "Median Cα RMSD (Å)", "Maximum (Å)", "Fraction within 1.5 Å"]
save_table(by, TAB, "pocket_benchmark_by_fold")
full = d[["set", "pdb_id", "uniprot_accession", "protein_name", "fold_family", "stratum", "mapping_coverage_pct", "global_ca_rmsd_A", "mean_global_plddt", "pocket_residues_matched", "mean_pocket_plddt", "pocket_ca_rmsd_global_sup_A", "pocket_heavy_atom_rmsd_A", "chi1_agree_frac", "contact_recovery", "ligand_clashes", "metal_ca_rmsd_A", "post_2018_cutoff"]].copy()
full.columns = ["Set", "PDB", "UniProt", "Protein", "Fold family", "Stratum", "Chain mapped (%)", "Global Cα RMSD (Å)", "Global pLDDT", "Pocket residues", "Pocket pLDDT", "Pocket Cα RMSD (Å)", "Heavy-atom RMSD (Å)", "χ1 agreement", "Contact recovery", "Ligand clashes", "Metal-shell RMSD (Å)", "Post-2018"]
save_table(full.round(2), TAB, "pocket_benchmark_full")
rho = spearmanr(e.mean_pocket_plddt, e.rmsd)
hi = e[e.band == "≥ 90"]
N.update(n_pairs=int(len(d)), n_eval=int(len(e)), n_original=int((e.set == "original_control").sum()), n_expanded=int((e.set == "expanded").sum()),
         spearman=float(rho[0]), p=float(rho[1]), n_hi=int(len(hi)), hi_median=float(hi.rmsd.median()), hi_within15=float((hi.rmsd <= 1.5).mean()),
         hi_gt15=hi[hi.rmsd > 1.5][["pdb_id", "rmsd", "mean_pocket_plddt", "mapping_coverage_pct", "protein_name"]].to_dict("records"),
         lo=e[e.band != "≥ 90"][["pdb_id", "rmsd", "mean_pocket_plddt"]].to_dict("records"), n_post2018=int((e.post_2018_cutoff == True).sum()),
         post2018_max=float(e[e.post_2018_cutoff == True].rmsd.max()), n_cluster40=int((e.cluster40_representative == True).sum()),
         strata=d.stratum.value_counts().to_dict(), clash_by_class=e.assign(c=pd.cut(e.rmsd, [0, 1, 1.5, 99], labels=["<=1", "1-1.5", ">1.5"])).groupby("c", observed=True).ligand_clashes.median().to_dict(),
         contact_by_class=e.assign(c=pd.cut(e.rmsd, [0, 1, 1.5, 99], labels=["<=1", "1-1.5", ">1.5"])).groupby("c", observed=True).contact_recovery.median().to_dict())
dump_numbers(N, TAB, "pocket_benchmark_numbers")
fams = sorted(e.fold_family.unique()); PAL = ["#28658c", "#b65327", "#007b73", "#6b4c9a", "#b08a1a", "#a8323e", "#4d4d4d", "#7aa6c2", "#d98cb3"]; cm = dict(zip(fams, PAL))
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter
TK = [0.2, 0.5, 1, 2, 5]
def logfmt(axis, ax_):
    axis.set_major_locator(FixedLocator(TK)); axis.set_major_formatter(FixedFormatter([str(t) for t in TK])); axis.set_minor_formatter(NullFormatter())
fig, ax = plt.subplots(2, 2, figsize=(11.2, 8.6), layout="constrained")
a = ax[0, 0]
for f in fams:
    for st, mk in (("original_control", "s"), ("expanded", "o")):
        s_ = e[(e.fold_family == f) & (e.set == st)]; sp, ss = s_[s_.role_stratum == "primary"], s_[s_.role_stratum == "secondary"]
        a.scatter(sp.mean_pocket_plddt, sp.rmsd, color=cm[f], marker=mk, s=44, edgecolor="white", lw=.6, label=f if st == "expanded" else None, zorder=3)
        a.scatter(ss.mean_pocket_plddt, ss.rmsd, facecolor="none", edgecolor=cm[f], marker=mk, s=44, lw=1.4, zorder=3)      # secondary stratum: covalent glycan or enzyme-associated (hollow)
p18 = e[e.post_2018_cutoff == True]; a.scatter(p18.mean_pocket_plddt, p18.rmsd, facecolor="none", edgecolor=INK, s=120, lw=1.2, zorder=4, label="released after 2018-04-30")
a.axhline(1.5, color=INK, ls="--", lw=1); a.set_yscale("log"); logfmt(a.yaxis, a); a.set_xlabel("Mean pocket pLDDT"); a.set_ylabel("Pocket Cα deviation (Å, log)")
for r in e[(e.rmsd > 1.4)].itertuples():
    a.annotate(r.pdb_id, (r.mean_pocket_plddt, r.rmsd), fontsize=7, xytext=(4, 4), textcoords="offset points")
a.legend(fontsize=6.3, loc="lower left", ncols=2, title="squares: original control; circles: expansion; hollow: secondary stratum", title_fontsize=6.3); panel(a, "A", f"Pocket accuracy versus confidence (n = {len(e)}; 39 primary)", grid="both")
a = ax[0, 1]
order = by.sort_values("Median Cα RMSD (Å)")["Fold family"].tolist()
for i, f in enumerate(order):
    v = e[e.fold_family == f].rmsd.values
    a.scatter(np.full(len(v), i) + np.random.default_rng(1).uniform(-.18, .18, len(v)), v, color=cm[f], s=30, alpha=.85, edgecolor="white", lw=.4)
    a.hlines(np.median(v), i - .3, i + .3, color=INK, lw=1.6)
a.axhline(1.5, color=INK, ls="--", lw=1); a.set_yscale("log"); logfmt(a.yaxis, a); sh = {"Hevein/Chitin-binding": "Hevein", "Jacalin-related": "Jacalin", "Ginkbilobin-like": "Ginkbi-\nlobin", "Other plant lectin": "Other", "Monocot GNA-like": "GNA-\nlike", "Legume L-type": "Legume", "Chitinase-like": "Chitinase-\nlike", "LysM-like": "LysM", "Ricin-B": "Ricin-B"}
a.set_xticks(range(len(order)), [f"{sh.get(o, o)}\nn={int((e.fold_family == o).sum())}" for o in order], fontsize=7)
a.set_ylabel("Pocket Cα deviation (Å, log)"); panel(a, "B", "By fold family")
a = ax[1, 0]
sc = a.scatter(e.rmsd, e.contact_recovery, c=e.chi1_agree_frac, cmap="viridis", vmin=.5, vmax=1, s=46, edgecolor="white", lw=.5)
a.set_xscale("log"); logfmt(a.xaxis, a); a.axvline(1.5, color=INK, ls="--", lw=1); a.set_xlabel("Pocket Cα deviation (Å, log)"); a.set_ylabel("Experimental contact residues recovered")
fig.colorbar(sc, ax=a, shrink=.8, pad=.02, label="χ1 agreement (≤ 30°)"); panel(a, "C", "Side-chain and contact fidelity", grid="both")
a = ax[1, 1]
cls = pd.cut(e.rmsd, [0, 1, 1.5, 99], labels=["≤ 1 Å", "1–1.5 Å", "> 1.5 Å"])
for i, c in enumerate(["≤ 1 Å", "1–1.5 Å", "> 1.5 Å"]):
    v = e[cls == c].ligand_clashes.values
    a.scatter(np.full(len(v), i) + np.random.default_rng(2).uniform(-.2, .2, len(v)), v, color=[TEAL, GOLD, RED][i], s=32, alpha=.85, edgecolor="white", lw=.4)
    a.hlines(np.median(v) if len(v) else 0, i - .3, i + .3, color=INK, lw=1.6)
a.set_xticks(range(3), [f"{c}\n(n={int((cls == c).sum())})" for c in ["≤ 1 Å", "1–1.5 Å", "> 1.5 Å"]], fontsize=8)
a.set_ylabel("AF heavy atoms < 2.2 Å from crystal sugar"); panel(a, "D", "Ligand clashes after global superposition")
save_fig(fig, FIG, "fig_07_expanded_pocket_benchmark")
print(json.dumps({k: N[k] for k in ["n_eval", "n_original", "n_expanded", "spearman", "p", "n_hi", "hi_median", "hi_within15", "hi_gt15", "lo", "n_post2018", "post2018_max", "n_cluster40", "clash_by_class", "contact_by_class"]}, indent=1, default=str))
print(pd.DataFrame(rows).to_string())
