"""Figure for the homologue-filtered recognition benchmark, drawn from the saved tables (run homologue_filter_analyze first)."""
import numpy as np
import pandas as pd

from workflows.lectin_common import BLUE, INK, MUTED, ORANGE, PURPLE, RED, TEAL, GOLD, panel, paths, save_fig

FIG, TAB = paths("lectin_provenance")
B = pd.read_csv(TAB / "homologue_filtered_blinded.csv"); SW_ = pd.read_csv(TAB / "homologue_filtered_sweep.csv"); SH = pd.read_csv(TAB / "shuffled_peptide_controls.csv")
SH = SH.rename(columns={"auroc_shuffled": "auroc"})
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), layout="constrained", gridspec_kw=dict(width_ratios=[1.1, 1.2, 1]))
cols = {"MMseqs2": BLUE, "ESM-2": ORANGE, "Smith–Waterman": TEAL, "Composition cosine": MUTED, "HMM (reference-built)": PURPLE, "HMM (Pfam)": GOLD}
a = ax[0]; eng = list(cols); x = np.arange(3); w = .13
for j, e in enumerate(eng):
    v = [B[(B.scenario == s) & (B.engine == e)].iloc[0] for s in ("S0", "S2", "S3")]
    a.bar(x + (j - 2.5) * w, [t.auroc for t in v], w, color=cols[e], edgecolor="white", label=e, yerr=[[t.auroc - t.lo for t in v], [t.hi - t.auroc for t in v]], error_kw=dict(lw=.8, capsize=1.5))
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(x, ["S0\nexisting reference", "S2\nhigh-identity\nhomologues removed", "S3\nhomologous domains\nremoved"], fontsize=8); a.set_ylim(.3, 1.05); a.set_ylabel("AUROC, 150 blinded queries (source-blocked 95%)"); a.legend(fontsize=7, ncols=3, loc="upper center", bbox_to_anchor=(.5, -.2), frameon=False); panel(a, "A", "Filtering the reference")
a = ax[1]
for e in ["MMseqs2", "Smith–Waterman", "HMM (reference-built)", "Composition cosine"]:
    for sc, ls in (("S0", "-"), ("S3", "--")):
        g = SW_[(SW_.scenario == sc) & (SW_.engine == e)].sort_values("length"); a.plot(range(len(g)), g.auroc, ls, color=cols[e], marker="o", ms=3.5, lw=1.5, label=f"{e}, {sc}" if sc == "S0" else None)
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(range(8), [8, 10, 12, 15, 20, 25, 35, 50]); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC (solid S0, dashed S3)"); a.legend(fontsize=7, loc="upper left"); panel(a, "B", "Peptide sweep by scenario", grid="both")
a = ax[2]
for e in ["Smith–Waterman", "HMM (reference-built)", "Composition cosine", "MMseqs2"]:
    g = SH[SH.engine == e].sort_values("length"); a.plot(range(len(g)), g.auroc, "-", color=cols[e], marker="s", ms=3.5, lw=1.5, label=e)
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(range(8), [8, 10, 12, 15, 20, 25, 35, 50]); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC of shuffled peptides"); a.set_ylim(.3, 1.0); a.legend(fontsize=7, loc="upper left"); panel(a, "C", "Shuffled-peptide controls", grid="both")
save_fig(fig, FIG, "fig_12_homologue_filtered_recognition")

# ---------------------------------------------------------------- display tables for the manuscript
from workflows.lectin_common import save_table

order = ["MMseqs2", "ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
d = B.copy(); d["AUROC (95% interval)"] = d.auroc.map("{:.3f}".format) + " (" + d.lo.map("{:.3f}".format) + "–" + d.hi.map("{:.3f}".format) + ")"
d["Difference from MMseqs2 (95% interval)"] = np.where(d.d_vs_mmseqs.isna(), "", d.d_vs_mmseqs.map("{:+.3f}".format) + " (" + d.d_lo.map("{:+.3f}".format) + " to " + d.d_hi.map("{:+.3f}".format) + ")")
d["Scenario"] = d.scenario.map({"S0": "S0 existing reference", "S2": "S2 high-identity homologues removed", "S3": "S3 homologous domains removed"})
d["engine"] = pd.Categorical(d.engine, order); d = d.sort_values(["scenario", "engine"])
save_table(d[["Scenario", "engine", "AUROC (95% interval)", "ap", "tpr5", "Difference from MMseqs2 (95% interval)"]].rename(columns={"engine": "Engine", "ap": "Average precision", "tpr5": "Sensitivity at 5% FPR"}), TAB, "homologue_filtered_blinded_display")
A = pd.read_csv(TAB / "decoy_audit_sensitivity.csv"); A["AUROC (95% interval)"] = A.auroc.map("{:.3f}".format) + " (" + A.lo.map("{:.3f}".format) + "–" + A.hi.map("{:.3f}".format) + ")"
P = A.pivot_table(index=["engine"], columns=["scenario", "group"], values="AUROC (95% interval)", aggfunc="first")
P.columns = [f"{s}: {g} (n = {int(A[(A.scenario == s) & (A.group == g)].n.iloc[0])})" for s, g in P.columns]; P = P.reindex(["MMseqs2", "ESM-2", "Smith–Waterman", "HMM (reference-built)"]).reset_index().rename(columns={"engine": "Engine"})
save_table(P, TAB, "decoy_audit_display")
rows = []
for e in ["MMseqs2", "Smith–Waterman", "Composition cosine", "Exact substring", "HMM (reference-built)", "HMM (Pfam)"]:
    for sc, lab in (("S0", "real, S0"), ("S3", "real, S3")):
        g = SW_[(SW_.scenario == sc) & (SW_.engine == e)].sort_values("length"); rows.append(dict(Engine=e, Peptides=lab, **{str(int(l)): f"{a:.2f}" for l, a in zip(g.length, g.auroc)}))
    g = SH[SH.engine == e].sort_values("length")
    if len(g):
        rows.append(dict(Engine=e, Peptides="shuffled, S0", **{str(int(l)): f"{a:.2f}" for l, a in zip(g.length, g.auroc)}))
save_table(pd.DataFrame(rows), TAB, "sweep_baselines_display")
H = pd.read_csv(TAB / "source_homology_audit.csv"); H["Class"] = np.where(H.is_lectin == 1, "lectin", "decoy")
save_table(H.assign(Source=H.source_accession, **{"Best Smith–Waterman hit": H.ref_id.str.replace("ATLAS_", ""), "Identity (%)": H.ident_pct, "Source coverage (%)": H.src_cov_pct, "Reference entries removed in S2": H.n_removed_s2.astype(int)})[["Source", "Class", "source_group", "length_aa", "Best Smith–Waterman hit", "Identity (%)", "Source coverage (%)", "Reference entries removed in S2"]].rename(columns={"source_group": "Source group", "length_aa": "Length (aa)"}), TAB, "source_homology_audit_display")
