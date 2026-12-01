"""Ranking uncertainty on a scenario grid (10,000 draws per scenario) and a three-axis, non-compensatory view.

Axes: structural readiness (identity, structure, CRD), biological evidence (glycan, anticancer) and identification priority.
Usage: python -m lectin_provenance.src.analyses.rank_scenarios
"""
import itertools, numpy as np, pandas as pd, matplotlib.pyplot as plt
from lectin_provenance.src.governance.preregister_rubric import RUBRIC_PATH
from lectin_provenance.src.io_utils import load_yaml
from workflows.lectin_common import ROOT, INK, MUTED, BLUE, ORANGE, TEAL, PURPLE, RED, GOLD, panel, paths, save_fig, save_table, dump_numbers

FIG, TAB = paths("lectin_provenance"); T = ROOT / "lectin_provenance/outputs/tables"
rub = load_yaml(RUBRIC_PATH); CR = ["identity", "structure", "glycan_evidence", "anticancer_evidence", "crd_pocket_feasibility"]
base = np.array([float(rub["criteria"][k]["weight"]) for k in CR]); scales = {k: rub["criteria"][k].get("scale", {}) for k in CR}
sc = pd.read_csv(T / "candidate_rubric_scores_reviewed_evidence.csv")
S0 = sc[["score_identity", "score_structure", "score_glycan_evidence", "score_anticancer_evidence", "score_crd_pocket_feasibility"]].values
C = len(sc); bd = np.where(sc.role == "bd_candidate")[0]; names = sc.candidate_id.values
unver = (sc.bioassayed_prep_identity_status == "species_mass_specificity_correspondence_unverified_local_prep").values
grade = sc.anticancer_grade.values; order = ["D", "C", "B", "A"]
gscore = {g: float(scales["anticancer_evidence"][g]) for g in order}
L3, NONE = float(scales["identity"]["L3"]), float(scales["structure"]["none"])
shiftable = np.array([g in ("B", "C") for g in grade])

def run(alpha, p_id, p_gr, n=10000, seed=1):
    rng = np.random.default_rng(seed)
    w = rng.dirichlet(alpha * base, size=n)
    M = np.broadcast_to(S0, (n, C, 5)).copy()
    dn = (rng.random((n, C)) < p_id) & unver[None, :]
    M[:, :, 0] = np.where(dn, L3, M[:, :, 0]); M[:, :, 1] = np.where(dn, NONE, M[:, :, 1]); M[:, :, 4] = np.where(dn, 0.0, M[:, :, 4])
    sh = (rng.random((n, C)) < p_gr) & shiftable[None, :]; up = rng.random((n, C)) < .5
    cur = np.array([order.index(g) for g in grade])[None, :]
    new = np.clip(cur + np.where(up, 1, -1), 0, 3)
    M[:, :, 3] = np.where(sh, np.vectorize(lambda i: gscore[order[i]])(new), M[:, :, 3])
    score = np.einsum("nck,nk->nc", M, w)[:, bd]
    rk = np.argsort(np.argsort(-score, axis=1), axis=1) + 1
    return (rk == 1).mean(0), (rk <= 2).mean(0)

ALPHA = [5, 10, 20, 50]; PID = [0, .25, .5, .75]; PGR = [0, .25, .5]
rows = []
for a, pi, pg in itertools.product(ALPHA, PID, PGR):
    r1, t2 = run(a, pi, pg)
    for k, ci in enumerate(bd):
        rows.append(dict(alpha=a, p_identity_downgrade=pi, p_grade_shift=pg, candidate=names[ci], rank1=r1[k], top2=t2[k]))
g = pd.DataFrame(rows); save_table(g.round(4), TAB, "rank_scenario_grid")
# Monte Carlo stability at the reference scenario
a1, b1 = run(10, .5, .25, seed=11); a2, b2 = run(10, .5, .25, seed=12)
mc = float(max(np.abs(a1 - a2).max(), np.abs(b1 - b2).max()))
summ = g.groupby("candidate").agg(rank1_min=("rank1", "min"), rank1_max=("rank1", "max"), top2_min=("top2", "min"), top2_max=("top2", "max")).reset_index()
summ = summ.sort_values("top2_max", ascending=False)
# three axes
w = dict(zip(CR, base)); r = sc.copy()
r["Structural readiness"] = (w["identity"] * r.score_identity + w["structure"] * r.score_structure + w["crd_pocket_feasibility"] * r.score_crd_pocket_feasibility) / (w["identity"] + w["structure"] + w["crd_pocket_feasibility"])
r["Biological evidence"] = (w["glycan_evidence"] * r.score_glycan_evidence + w["anticancer_evidence"] * r.score_anticancer_evidence) / (w["glycan_evidence"] + w["anticancer_evidence"])
# Preparation-verification priority: categorical, from the preparation axis (P level of the two-axis classification) and the study-specific evidence grade; no probabilities are assigned.
tw = pd.read_csv(TAB / "two_axis_classification.csv").assign(cid=lambda x: x.Candidate.replace({"Pea lectin": "PEA", "KRL-2": "KRL2", "DLL-II": "DLLII"})).set_index("cid")
ACTION = {"P0": "identify the protein (de novo sequencing against a species transcriptome)", "P1": "link a database sequence to the preparation (peptide mass fingerprinting or sequencing)", "P2": "confirm that the deposited construct is the assayed protein (mass and peptide data)", "P3": "match the partial peptide data to a full sequence", "P4": "none: construct-resolved reference"}
r["Preparation axis"] = r.candidate_id.map(tw["Preparation axis"]); r["Resource axis"] = r.candidate_id.map(tw["Resource axis"])
r["Verification priority"] = np.where(r["Preparation axis"] == "P4", "none", r.anticancer_grade.map({"B": "high", "C": "medium", "D": "low", "A": "high"}))
r["Verification step"] = r["Preparation axis"].map(ACTION)
r["Eligible for structure-based work"] = np.where((r.identity_level == "L1"), "yes (linkage caveat)" if True else "", "no: no linked structure")
r.loc[(r.identity_level == "L1") & (r.bioassayed_prep_identity_status == "confirmed_direct_linkage"), "Eligible for structure-based work"] = "yes (construct-resolved)"
ax_tab = r[r.role == "bd_candidate"][["candidate_id", "identity_level", "Resource axis", "Preparation axis", "anticancer_grade", "Structural readiness", "Biological evidence", "Verification priority", "Verification step", "Eligible for structure-based work"]].assign(_o=lambda x: x["Verification priority"].map({"high": 0, "medium": 1, "low": 2, "none": 3})).sort_values(["_o", "Biological evidence"], ascending=[True, False]).drop(columns="_o")
ax_tab.columns = ["Candidate", "Legacy tier", "Resource axis", "Preparation axis", "Grade", "Structural readiness", "Biological evidence", "Verification priority", "Verification step", "Eligible for structure-based work"]
save_table(ax_tab.round(2), TAB, "three_axis_prioritisation")
save_table(summ.round(3).rename(columns={"candidate": "Candidate", "rank1_min": "Rank-1 min", "rank1_max": "Rank-1 max", "top2_min": "Top-2 min", "top2_max": "Top-2 max"}), TAB, "rank_scenario_range")
# figure
fig, ax = plt.subplots(1, 4, figsize=(16.5, 4.4), layout="constrained", gridspec_kw=dict(width_ratios=[1, 1, 1.15, .95]))
for a_, cand in zip(ax[:2], ["TCSL", "MCL"]):
    m = g[(g.candidate == cand) & (g.p_grade_shift == .25)].pivot(index="p_identity_downgrade", columns="alpha", values="rank1") * 100
    im = a_.imshow(m.values, cmap="viridis", vmin=0, vmax=100, aspect="auto", origin="lower")
    a_.set_xticks(range(4), ALPHA); a_.set_yticks(range(4), [f"{p:.2f}" for p in PID]); a_.set_xlabel("Dirichlet concentration"); a_.set_ylabel("P(identity downgrade)")
    for i in range(4):
        for j in range(4): a_.text(j, i, f"{m.values[i, j]:.0f}", ha="center", va="center", fontsize=8, color="white" if m.values[i, j] < 55 else "black")
    panel(a_, "AB"[["TCSL", "MCL"].index(cand)], f"{cand}: probability of ranking first (%)", grid=None)
fig.colorbar(im, ax=ax[:2], shrink=.8, pad=.02)
d_ = ax[3]; top = summ.sort_values("top2_max", ascending=False).head(6).iloc[::-1]
for k_, r_ in enumerate(top.itertuples()):
    d_.hlines(k_, 100 * r_.top2_min, 100 * r_.top2_max, color=BLUE, lw=6, alpha=.8); d_.hlines(k_ - .25, 100 * r_.rank1_min, 100 * r_.rank1_max, color=ORANGE, lw=4, alpha=.9)
d_.set_yticks(range(len(top)), top.candidate.values); d_.set_xlim(0, 102); d_.set_xlabel("Probability across the 48 scenarios (%)"); d_.plot([], [], color=BLUE, lw=6, label="top two"); d_.plot([], [], color=ORANGE, lw=4, label="rank first"); d_.legend(fontsize=7.5, loc="lower right"); panel(d_, "D", "Range across scenarios", grid="x")
a_ = ax[2]; q = r[r.role == "bd_candidate"]
col = {"L1": TEAL, "L3": ORANGE, "L4": RED}
a_.scatter(q["Structural readiness"], q["Biological evidence"], s=110, c=[col[x] for x in q.identity_level], alpha=.8, edgecolor=[{"high": "black", "medium": "#555555", "low": "#aaaaaa", "none": "white"}[v] for v in q["Verification priority"]], linewidths=1.6)
grp = q.assign(_x=q["Structural readiness"].round(1), _y=q["Biological evidence"].round(1)).groupby(["_x", "_y"]).agg(candidate_id=("candidate_id", lambda v: "\n".join(v)), x=("Structural readiness", "mean"), y=("Biological evidence", "mean")).reset_index()
for _, g_ in grp.iterrows():
    a_.annotate(g_.candidate_id, (g_["x"], g_["y"]), fontsize=7, xytext=((0, 13) if g_["x"] > .7 else (-14, 0) if g_["x"] < .05 else (14, 0)), textcoords="offset points", va="center", ha="center" if g_["x"] > .7 else "right" if g_["x"] < .05 else "left")
a_.set_xlim(-.3, 1.05)
a_.set_xlabel("Structural readiness"); a_.set_ylabel("Biological evidence"); panel(a_, "C", "Readiness versus evidence", grid="both"); a_.scatter([], [], s=110, facecolor="none", edgecolor="black", lw=1.6, label="high verification priority"); a_.scatter([], [], s=110, facecolor="none", edgecolor="#aaaaaa", lw=1.6, label="medium or low"); a_.legend(fontsize=7, loc="lower right")
save_fig(fig, FIG, "fig_08_rank_scenarios_and_axes")
dump_numbers(dict(mc_max_abs_diff=mc, n_scenarios=len(ALPHA) * len(PID) * len(PGR), draws=10000), TAB, "rank_scenario_numbers")
print("MC max abs diff", round(mc, 4)); print(summ.round(3).to_string()); print(ax_tab.round(2).to_string())
