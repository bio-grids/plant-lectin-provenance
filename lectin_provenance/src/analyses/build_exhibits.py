"""Exhibits: endpoint-completeness audit, publication timeline, rank-acceptability analysis,
pLDDT calibration of the AlphaFold DB pocket control, candidate sequence-identity matrix.

Usage (repo root, md-analysis image):
    python -m lectin_provenance.src.analyses.build_exhibits
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

from workflows.lectin_common import (BLUE, CATEGORICAL, GOLD, INK, MUTED, ORANGE, PURPLE, RED, ROOT, TEAL,
                                        dump_numbers, panel, paths, save_fig, save_table)

STUDY = ROOT / "lectin_provenance"
T = STUDY / "outputs" / "tables"
FIG, TAB = paths("lectin_provenance")
NUM = {}


def endpoint_completeness():
    # Use the consensus states for the Bangladeshi cohort.
    from lectin_provenance.src.analyses.endpoint_table_consensus import build
    build(); return
    e = pd.read_csv(T / "independent_group_endpoints.csv")
    ov = pd.read_csv(TAB / "endpoint_fulltext_overrides.csv")
    for r in ov.itertuples():
        e.loc[e.pmid == r.pmid, r.field] = (str(r.value) == "True")
    e["group"] = np.where(e.cohort == "bd", "Bangladeshi-preparation papers (n=12)", "Independent-group lectin papers (n=13)")
    cols = {
        "In vitro EAC": e.eac_in_vitro.astype(bool), "In vivo EAC": e.eac_in_vivo.astype(bool),
        "Human cell line": e.human_cell_lines.notna(), "Reported potency (IC50/LC50)": e.potency_ic50_lc50.notna(),
        "Normal-cell control verified": ~e.normal_cell_control.isin(["not_verified_in_abstract"]) & e.normal_cell_control.notna(),
        "Independent cohort": e.independent_cohort.astype(bool), "Agglutination-inhibiting sugar named": e.agglutination_inhibition_sugars.notna(),
        "Sugar blocks cancer endpoint": e.sugar_blocking_of_cancer_endpoint.astype(bool)}
    mat = pd.DataFrame({k: v.groupby(e.group).sum() for k, v in cols.items()}).T
    tot = e.groupby("group").size()
    tab = mat.copy()
    for g in mat.columns:
        tab[g] = [f"{int(v)}/{tot[g]}" for v in mat[g]]
    tab.index.name = "Endpoint"
    save_table(tab.reset_index(), TAB, "endpoint_completeness")
    NUM["endpoint"] = {k: {g: int(mat.loc[k, g]) for g in mat.columns} for k in mat.index}
    NUM["endpoint_totals"] = tot.to_dict()
    # per-paper matrix (bd) with candidate names
    bd = e[e.cohort == "bd"].copy()
    pm = pd.DataFrame({k: v[e.cohort == "bd"].astype(int) for k, v in cols.items()})
    pm.index = bd.candidate_id.values
    fig, ax = plt.subplots(1, 2, figsize=(10.2, 4.1), layout="constrained", gridspec_kw=dict(width_ratios=[1.15, 1]))
    a = ax[0]
    a.imshow(pm.values, cmap=matplotlib_cmap(), vmin=0, vmax=1, aspect="auto")
    a.set_xticks(range(pm.shape[1]), [c.replace(" (", "\n(") for c in pm.columns], rotation=40, ha="right", fontsize=7)
    a.set_yticks(range(len(pm)), pm.index, fontsize=8)
    a.set_xticks(np.arange(-.5, pm.shape[1]), minor=True); a.set_yticks(np.arange(-.5, len(pm)), minor=True)
    a.grid(which="minor", color="white", lw=1.5); a.tick_params(which="minor", length=0)
    panel(a, "A", "Endpoint coverage per Bangladeshi paper", grid=None)
    a = ax[1]
    pct = (mat / tot * 100)
    y = np.arange(len(pct)); w = .38
    a.barh(y - w / 2, pct.iloc[:, 0], w, color=BLUE, label=pct.columns[0].split(" (")[0], alpha=.9)
    a.barh(y + w / 2, pct.iloc[:, 1], w, color=ORANGE, label=pct.columns[1].split(" (")[0], alpha=.9)
    a.set_yticks(y, pct.index, fontsize=7.5); a.invert_yaxis(); a.set_xlabel("Papers reporting endpoint (%)")
    a.legend(fontsize=7, loc="lower right"); panel(a, "B", "Group-level completeness", grid="x")
    save_fig(fig, FIG, "fig_01_endpoint_completeness")


def matplotlib_cmap():
    from matplotlib.colors import ListedColormap
    return ListedColormap(["#eef2f4", TEAL])


def timeline():
    p = pd.read_csv(T / "bd_lectin_papers.csv")
    prov = pd.read_csv(T / "literature_search_provenance.csv")
    p = p.merge(prov[["pmid", "inclusion_status", "full_text_access"]], on="pmid", how="left")
    fig, ax = plt.subplots(1, 2, figsize=(9.8, 3.8), layout="constrained")
    a = ax[0]
    inc = p[p.inclusion_status == "included"]
    yrs = np.arange(1985, 2027, 5)
    bins = pd.cut(inc.year, list(yrs) + [2027], right=False)
    ct = pd.crosstab(bins, inc.registry_group)
    bottom = np.zeros(len(ct))
    nm = {"candidate": "Candidate and target records", "support": "Supporting records"}
    for c, col in zip(ct.columns, [BLUE, ORANGE, TEAL]):
        a.bar(range(len(ct)), ct[c], bottom=bottom, color=col, label=nm.get(c, c), alpha=.9); bottom += ct[c].values
    a.set_xticks(range(len(ct)), [f"{int(i.left)}–{int(i.right)-1}" for i in ct.index], rotation=35, ha="right", fontsize=7.5)
    a.set_ylabel("Included records"); a.legend(fontsize=7); panel(a, "A", "Publication years of included records")
    a = ax[1]
    per = p[(p.inclusion_status == "included") & p.candidate_id.notna()].candidate_id.value_counts().sort_values()
    a.barh(range(len(per)), per.values, color=TEAL, alpha=.9)
    a.set_yticks(range(len(per)), per.index, fontsize=7.5); a.set_xlabel("Included records per dossier")
    panel(a, "B", "Evidence depth per dossier", grid="x")
    save_fig(fig, FIG, "fig_02_corpus_timeline_access")
    NUM["corpus"] = dict(n=int(len(p)), included=int((p.inclusion_status == "included").sum()),
                         median_year=float(inc.year.median()), year_min=int(inc.year.min()), year_max=int(inc.year.max()),
                         groups=inc.registry_group.value_counts().to_dict())
    # citation graph
    cg = pd.read_csv(STUDY / "data/literature/bd_lectin_citation_graph.csv")
    NUM["citation_graph"] = dict(edges=int(len(cg)), both_in_network=int((cg.source_in_network & cg.target_in_network).sum()),
                                 source_in_network=int(cg.source_in_network.sum()), target_in_network=int(cg.target_in_network.sum()))


def rank_acceptability():
    """Uses only the refined sensitivity tables (the first draw file predates the revised grade and identity inputs)."""
    base = pd.read_csv(T / "dirichlet_sensitivity_reviewed_evidence.csv").set_index("candidate_id")
    lj = pd.read_csv(T / "joint_uncertainty_sensitivity.csv").set_index("candidate_id")
    sc = pd.read_csv(T / "candidate_rubric_scores_reviewed_evidence.csv")
    bd = sc[sc.role == "bd_candidate"].sort_values("composite_score", ascending=False)
    cand = bd.candidate_id.tolist(); comp = bd.set_index("candidate_id")
    w = {"score_identity": .25, "score_structure": .20, "score_glycan_evidence": .20, "score_anticancer_evidence": .20, "score_crd_pocket_feasibility": .15}
    r1w = base.loc[cand, "bd_rank1_probability"].fillna(0).values * 100; r1j = lj.loc[cand, "joint_bd_rank1_probability"].fillna(0).values * 100
    t2w = base.loc[cand, "bd_top2_probability"].fillna(0).values * 100; t2j = lj.loc[cand, "joint_bd_top2_probability"].fillna(0).values * 100
    fig, ax = plt.subplots(1, 3, figsize=(11.6, 4.3), layout="constrained")
    y = np.arange(len(cand)); h = .38
    a = ax[0]
    a.barh(y - h / 2, r1w, h, color=BLUE, label="weights varied", alpha=.9); a.barh(y + h / 2, r1j, h, color=ORANGE, label="weights + grades + identity", alpha=.9)
    a.set_yticks(y, cand, fontsize=8); a.invert_yaxis(); a.set_xlabel("Probability of ranking first (%)"); a.legend(fontsize=7, loc="lower right")
    panel(a, "A", "Rank-1 probability", grid="x")
    a = ax[1]; left = np.zeros(len(cand))
    for (k, wt), col in zip(w.items(), CATEGORICAL):
        v = comp.loc[cand, k].values * wt; a.barh(y, v, left=left, color=col, label=k.replace("score_", "").replace("_", " ") + f" ({wt})", alpha=.9); left += v
    a.set_yticks(y, cand, fontsize=8); a.invert_yaxis(); a.set_xlabel("Weighted composite score"); a.legend(fontsize=6.2, loc="lower right")
    panel(a, "B", "Composite decomposition", grid="x")
    a = ax[2]
    a.hlines(y, t2j, t2w, color=MUTED, lw=1.2)
    a.scatter(t2w, y, color=BLUE, s=34, zorder=3); a.scatter(t2j, y, color=ORANGE, s=34, zorder=3)
    a.set_yticks(y, cand, fontsize=8); a.invert_yaxis(); a.set_xlabel("Probability of ranking in top two (%)")
    panel(a, "C", "Top-two stability", grid="x")
    save_fig(fig, FIG, "fig_03_rank_acceptability")
    out = pd.DataFrame({"Candidate": cand, "Point score": comp.loc[cand, "composite_score"].round(3).values,
                        "Rank-1 % (weights)": r1w.round(1), "Rank-1 % (joint)": r1j.round(1),
                        "Top-2 % (weights)": t2w.round(1), "Top-2 % (joint)": t2j.round(1)})
    save_table(out, TAB, "rank_stability")
    NUM["rank_stability"] = out.to_dict("records")


def plddt_calibration():
    h = pd.read_csv(T / "heldout_af2_pocket_control_contact_mapping.csv")
    ev = h[h.pocket_evaluable]
    rho = spearmanr(ev.mean_pocket_plddt, ev.pocket_ca_rmsd_global_sup_A)
    NUM["plddt"] = dict(n_eval=int(len(ev)), spearman_rho=float(rho[0]), p=float(rho[1]),
                        median_rmsd=float(ev.pocket_ca_rmsd_global_sup_A.median()),
                        median_rmsd_plddt_ge_90=float(ev[ev.mean_pocket_plddt >= 90].pocket_ca_rmsd_global_sup_A.median()),
                        n_plddt_ge_90=int((ev.mean_pocket_plddt >= 90).sum()),
                        max_rmsd_plddt_ge_90=float(ev[ev.mean_pocket_plddt >= 90].pocket_ca_rmsd_global_sup_A.max()),
                        outlier=ev.loc[ev.pocket_ca_rmsd_global_sup_A.idxmax(), ["pdb_id", "pocket_ca_rmsd_global_sup_A", "mean_pocket_plddt"]].to_dict())
    fig, ax = plt.subplots(1, 3, figsize=(11.2, 3.8), layout="constrained")
    fams = sorted(h.fold_family.unique()); cm = dict(zip(fams, CATEGORICAL))
    a = ax[0]
    for f in fams:
        s = ev[ev.fold_family == f]; a.scatter(s.mean_pocket_plddt, s.pocket_ca_rmsd_global_sup_A, color=cm[f], s=48, label=f, edgecolor="white", lw=.6)
    offs = {"3C9Z": (-14, -13), "1M2T": (-4, 7), "1ABR": (-12, -17), "9C4I": (10, 7), "4U36": (12, -14), "2UVO": (8, 3), "5T5L": (-18, 6), "3DZW": (-4, 8), "1EN2": (5, 3)}
    for r in ev.itertuples():
        a.annotate(r.pdb_id, (r.mean_pocket_plddt, r.pocket_ca_rmsd_global_sup_A), fontsize=6.8, xytext=offs.get(r.pdb_id, (3, 3)), textcoords="offset points", arrowprops=dict(arrowstyle="-", color="#9aaab2", lw=.5))
    a.axhline(1.5, color=INK, ls="--", lw=1); a.set_xlabel("Mean pocket pLDDT"); a.set_ylabel("Pocket Cα deviation (Å)")
    a.legend(fontsize=6.8, loc="upper center", bbox_to_anchor=(.62, .98), ncols=1); panel(a, "A", "Pocket accuracy versus confidence", grid="both")
    a = ax[1]
    a.scatter(h.mean_global_plddt, h.global_ca_rmsd_A, c=[cm[f] for f in h.fold_family], s=40, edgecolor="white", lw=.6)
    a.set_yscale("log"); a.axhline(2.0, color=INK, ls="--", lw=1)
    a.set_xlabel("Mean global pLDDT"); a.set_ylabel("Global Cα RMSD (Å, log)")
    off2 = {"5D5G": (-24, 5), "5T1X": (5, 5)}
    for r in h[h.global_ca_rmsd_A > 3].itertuples():
        a.annotate(r.pdb_id, (r.mean_global_plddt, r.global_ca_rmsd_A), fontsize=6.8, xytext=off2.get(r.pdb_id, (4, 4)), textcoords="offset points")
    panel(a, "B", "Global fold accuracy (all 18)", grid="both")
    a = ax[2]
    cats = h.groupby(["stratum", "fold_family"]).size().unstack(fill_value=0)
    nice = {"holo_carb_evaluable": "Carbohydrate holo\n(9 evaluable, 1 unmapped)", "apo_no_ligand": "Apo,\nno ligand", "non_carb_ligand_only": "Non-carbohydrate\nligand only", "apo_metal_shell_only": "Apo,\nmetal shell only"}
    order_s = ["holo_carb_evaluable", "non_carb_ligand_only", "apo_no_ligand", "apo_metal_shell_only"]
    left = np.zeros(len(order_s))
    for f in fams:
        v = np.array([cats.loc[st, f] if f in cats.columns else 0 for st in order_s]); a.barh(range(len(order_s)), v, left=left, color=cm[f], label=f, alpha=.92); left += v
    a.set_yticks(range(len(order_s)), [nice[x] for x in order_s], fontsize=7.5); a.invert_yaxis(); a.set_xlabel("Held-out structures")
    for i, tot in enumerate(left): a.text(tot + .15, i, f"{int(tot)}", va="center", fontsize=8)
    a.set_xlim(0, 12); a.legend(fontsize=6.5, loc="lower right")
    panel(a, "C", "Why 9 of 18 are evaluable")
    save_fig(fig, FIG, "fig_04_plddt_calibration")
    tab = h[["pdb_id", "fold_family", "stratum", "global_ca_rmsd_A", "mean_global_plddt", "pocket_residues_matched", "pocket_ca_rmsd_global_sup_A", "pocket_heavy_atom_rmsd_A", "metal_ca_rmsd_A", "mean_pocket_plddt"]].round(2)
    tab.columns = ["PDB", "Fold family", "Stratum", "Global Cα RMSD (Å)", "Global pLDDT", "Pocket residues", "Pocket Cα RMSD (Å)", "Pocket heavy-atom RMSD (Å)", "Metal-shell Cα RMSD (Å)", "Pocket pLDDT"]
    save_table(tab, TAB, "heldout_pocket_control_full")


def sequence_identity():
    from Bio import SeqIO
    from Bio.Align import PairwiseAligner, substitution_matrices
    recs = list(SeqIO.parse(STUDY / "data/sequences/candidate_lectins.fasta", "fasta"))
    names = [r.id.split("|")[0] for r in recs]
    al = PairwiseAligner(); al.substitution_matrix = substitution_matrices.load("BLOSUM62"); al.open_gap_score = -11; al.extend_gap_score = -1; al.mode = "global"
    n = len(recs); M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                M[i, j] = 100; continue
            if j < i:
                M[i, j] = M[j, i]; continue
            a = al.align(str(recs[i].seq), str(recs[j].seq))[0]
            ident = sum(1 for (s1, e1), (s2, e2) in zip(*a.aligned) for k in range(e1 - s1) if recs[i].seq[s1 + k] == recs[j].seq[s2 + k])
            M[i, j] = 100 * ident / min(len(recs[i].seq), len(recs[j].seq))
    meta = pd.read_csv(T / "identity_levels.csv").set_index("candidate_id")
    lv = [meta.identity_level.get(nm.replace("KRL-2", "KRL2"), "?") for nm in names]
    order = np.argsort([(l, nm) for l, nm in zip(lv, names)], axis=0)[:, 0] if False else np.arange(n)
    fig, ax = plt.subplots(1, 2, figsize=(10.4, 4.4), layout="constrained", gridspec_kw=dict(width_ratios=[1.25, 1]))
    a = ax[0]; im = a.imshow(M, cmap="viridis", vmin=0, vmax=100)
    a.set_xticks(range(n), [f"{nm} ({l})" for nm, l in zip(names, lv)], rotation=60, ha="right", fontsize=6.8)
    a.set_yticks(range(n), [f"{nm} ({l})" for nm, l in zip(names, lv)], fontsize=6.8)
    fig.colorbar(im, ax=a, shrink=.8, pad=.02, label="Global identity over shorter chain (%)"); panel(a, "A", "Pairwise identity of 15 candidate sequences", grid=None)
    esm = pd.read_csv(T / "candidate_esm2_placement.csv")
    a = ax[1]
    colors = [TEAL if r.annotated_fold.split(" (")[0] == r.esm2_top1_fold else RED for r in esm.itertuples()]
    a.barh(range(len(esm)), esm.esm2_top1_cosine, color=colors, alpha=.9)
    a.set_yticks(range(len(esm)), [f"{r.candidate_id} ({r.identity_level})" for r in esm.itertuples()], fontsize=7.5); a.invert_yaxis()
    a.set_xlim(.9, 1.0); a.set_xlabel("ESM-2 cosine to nearest reference"); panel(a, "B", "Nearest-reference fold agreement (teal = agrees)", grid="x")
    save_fig(fig, FIG, "fig_05_sequence_identity_matrix")
    iu = np.triu_indices(n, 1)
    NUM["identity"] = dict(n=int(n), median_pairwise=float(np.median(M[iu])), max_pairwise=float(M[iu].max()),
                           top_pairs=[(names[i], names[j], round(float(M[i, j]), 1)) for i, j in sorted(zip(*iu), key=lambda ij: -M[ij])[:6]],
                           esm_fold_agree=int(sum(c == TEAL for c in colors)), esm_n=int(len(esm)))
    save_table(pd.DataFrame(M.round(1), index=names, columns=names).reset_index().rename(columns={"index": "Candidate"}), TAB, "pairwise_identity")


def dossier_tables():
    cw = pd.read_csv(T / "preparation_to_structure_crosswalk.csv"); rs = pd.read_csv(T / "candidate_rubric_scores_reviewed_evidence.csv")
    gp = pd.read_csv(T / "glycan_plausibility_recomputed_descriptors.csv")
    d = cw.merge(rs[["candidate_id", "composite_score", "overall_rank"]], on="candidate_id").merge(gp[["candidate_id", "literature_inhibitory_sugars", "taca_motif_plausibility"]], on="candidate_id")
    d["link"] = d.bioassayed_prep_identity_status.str.replace("_", " ")
    d["pdb_ids"] = d.pdb_ids.fillna("").map(lambda v: "none" if not v else (v if v.count(";") < 3 else f"{v.count(';')+1} entries ({';'.join(v.split(';')[:3])}…)"))
    d["role"] = d.role.map({"bd_candidate": "Bangladeshi", "reference_comparator": "Comparator", "project_target": "Target"})
    d["literature_inhibitory_sugars"] = d.literature_inhibitory_sugars.str.replace("none_verified_in_registry", "none verified")
    out = d[["lectin", "species", "role", "identity_level", "pdb_ids", "link", "anticancer_grade", "composite_score", "literature_inhibitory_sugars"]].copy()
    out["composite_score"] = out.composite_score.round(2)
    out.columns = ["Lectin", "Species", "Role", "Identity", "PDB entries", "Preparation linkage", "Grade", "Composite", "Sugars reported to inhibit"]
    save_table(out, TAB, "dossier_master")
    an = pd.read_csv(T / "literature_anomaly_reconciliation.csv"); save_table(an, TAB, "anomaly_reconciliation")
    risk = pd.read_csv(T / "l1_l2_processing_and_risk_profile.csv")[["candidate_id", "length_aa", "proteolytic_processing", "n_glyc_sequons_count", "cys_count", "annotated_disulfides", "rip_or_glycosidase_risk"]]
    save_table(risk, TAB, "processing_risk")
    ex = pd.read_csv(T / "extractor_validation_summary.csv"); save_table(ex.round(3), TAB, "extractor_validation")
    bc = pd.read_csv(T / "blinded_control_bootstrap_ci.csv")
    # AUROC intervals come from the single paired source-blocked bootstrap of the four-engine run, so the main-text table and the display table agree
    h = pd.read_csv(TAB / "hmm_baseline_blinded.csv"); qmap = {"all": "All 150 blinded queries", "full": "Full-length", "truncated_50pct": "Truncated to 50%", "short_fragment_35aa": "35-aa fragment"}; emap = {"mmseqs2": "MMseqs2", "esm2_t33_650M": "ESM-2"}
    for i, r in bc.iterrows():
        m = h[(h["Query set"] == qmap[r["mode"]]) & (h.Engine == emap[r["engine"]])]
        if len(m):
            bc.loc[i, ["auroc_ci95_lo", "auroc_ci95_hi"]] = [m["AUROC lo"].iloc[0], m["AUROC hi"].iloc[0]]
    save_table(bc.round(3), TAB, "blinded_control_full")
    NUM["extractor"] = ex.round(3).to_dict("records")


if __name__ == "__main__":
    endpoint_completeness(); print(1)
    timeline(); print(2)
    rank_acceptability(); print(3)
    plddt_calibration(); print(4)
    sequence_identity(); print(5)
    dossier_tables(); print(6)
    dump_numbers(NUM, TAB)
