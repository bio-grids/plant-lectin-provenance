"""Main Figures 1-4 of the manuscript, drawn from the saved tables.

1  Registry flow, resource x preparation evidence matrix and concrete identity conflicts
2  Endpoint coverage of the anticancer evidence, network concentration
3  Sequence recognition: engines, peptide sweep, paired intervals, reference audit
4  Molecular identification feasibility: peptide uniqueness, competitors and verification priority
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.main_article_figures
"""
from __future__ import annotations

import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch

from workflows.lectin_common import BLUE, GOLD, INK, LIGHT, MUTED, ORANGE, PURPLE, RED, TEAL, ROOT, panel, paths, save_fig

STUDY = ROOT / "lectin_provenance"; FIG, TAB = paths("lectin_provenance"); T = STUDY / "outputs/tables"
tw = pd.read_csv(TAB / "two_axis_classification.csv")

# ------------------------------------------------------------------ Figure 1
fig = plt.figure(figsize=(15, 5.8), layout="constrained"); gs = fig.add_gridspec(1, 3, width_ratios=[.95, 1.15, 1.25])
a = fig.add_subplot(gs[0]); a.axis("off"); panel(a, "A", "Evidence flow", grid=None)
boxes = [("46 indexed records\n(44 eligible)", .88), ("29 papers assessed\n16 Bangladeshi preparations\n13 independent-group", .66), ("22 dossiers\n16 Bangladeshi candidates\n5 comparators + DLL-II", .43), ("Resource axis R0–R3\nPreparation axis P0–P4", .20)]
for k, (t, y) in enumerate(boxes):
    a.add_patch(FancyBboxPatch((.08, y - .085), .84, .17, boxstyle="round,pad=0.01", fc=LIGHT, ec=MUTED, lw=1)); a.text(.5, y, t, ha="center", va="center", fontsize=9, color=INK)
    if k < 3:
        a.annotate("", (.5, boxes[k + 1][1] + .09), (.5, y - .09), arrowprops=dict(arrowstyle="->", color=MUTED))
a.set_xlim(0, 1); a.set_ylim(0, 1)
a = fig.add_subplot(gs[1]); panel(a, "B", "Resource availability and preparation linkage", grid=None)
M = np.zeros((4, 5), int)
for r in tw.itertuples():
    M[int(r._3[1]), int(r._4[1])] += 1        # resource axis R0-R3, preparation axis P0-P4
im = a.imshow(M, cmap="Blues", vmin=0, vmax=7, origin="lower", aspect="auto")
for i in range(4):
    for j in range(5):
        a.text(j, i, str(M[i, j]) if M[i, j] else "", ha="center", va="center", fontsize=11, color="white" if M[i, j] > 3 else INK, fontweight="bold")
a.set_xticks(range(5), ["P0\nunresolved", "P1\nspecies", "P2\nbiochemical", "P3\npartial\nsequence", "P4\nconstruct-\nresolved"], fontsize=8); a.set_yticks(range(4), ["R0 no sequence", "R1 sequence", "R2 predicted\nstructure", "R3 experimental\nstructure"], fontsize=8)
a.set_xlabel("Is the assayed preparation this protein?"); a.set_ylabel("Best molecular resource for the species protein"); a.text(4, 2.72, "reference constructs", ha="center", fontsize=7, color="white", style="italic")
a = fig.add_subplot(gs[2]); a.axis("off"); panel(a, "C", "Concrete identity conflicts", grid=None)
conf = [("DLL-II", "crystallised subunits 31.1 / 29.9 kDa vs 30.7 / 28.8 kDa by MS: glycoform mass difference"), ("TCSL", "56 kDa seed lectin; an earlier report gives 41 and 22 kDa subunits; no peptide data"),
        ("MCL", "affinity preparation; structural homologue 4ZGR described as non-toxic"), ("MOSL", "17 kDa seed lectin; structure 5WUZ belongs to an unlinked ~4.6 kDa protein"),
        ("AML", "purified protein 11 kDa; cDNA encodes a 29.7 kDa precursor from another laboratory"), ("KRL / KRL-2", "two different dossiers: 29 kDa with N-terminal ADTIVAV vs 21 kDa, composition only"),
        ("TDSL", "57 kDa; an earlier report gives 24 and 37 kDa subunits")]
y = .93
for n, t in conf:
    a.text(.0, y, n, fontsize=9, fontweight="bold", color=INK, va="top"); a.text(.22, y, "\n".join(__import__("textwrap").wrap(t, 52)), fontsize=8.2, color=MUTED, va="top"); y -= .135
save_fig(fig, FIG, "fig_main_01_provenance_framework")

# ------------------------------------------------------------------ Figure 2 (consensus states for the 16 Bangladeshi preparation papers)
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

C = pd.read_csv(STUDY / "adjudication/adjudication_consensus.csv", dtype=str, keep_default_na=False); T2 = pd.read_csv(TAB / "endpoint_completeness.csv")
EPS = [("EAC in vitro", "eac_in_vitro"), ("EAC in vivo", "eac_in_vivo"), ("Human cell line", "human_cell_lines"), ("Tumour-cell potency", "potency_tumour"), ("Brine-shrimp LC50", "brine_shrimp_lc50"), ("Normal-animal comparison", "normal_animal_comparison"),
       ("Normal-cell control", "normal_cell_control"), ("Inhibiting sugar named", "inhibiting_sugars"), ("Sugar blocks cancer endpoint", "sugar_blocks_cancer_endpoint")]
Mx = np.array([[{"NF": 0, "R": 1, "NA": 2}[C.iloc[i][c]] for _, c in EPS] for i in range(len(C))])
fig = plt.figure(figsize=(15, 5.8), layout="constrained"); gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1.1, .9])
a = fig.add_subplot(gs[0]); a.imshow(Mx, cmap=ListedColormap(["#eef3f5", TEAL, GOLD]), vmin=0, vmax=2, aspect="auto"); a.set_xticks(range(len(EPS)), [e for e, _ in EPS], rotation=45, ha="right", fontsize=8); a.set_yticks(range(len(C)), [f"{c} ({y})" for c, y in zip(C.candidate, ["2017", "2019", "2021", "2018", "2024", "2016", "2015", "2024", "2024", "2021", "2019", "2024", "2011", "2011", "2013", "2012"])], fontsize=8)
a.set_xticks(np.arange(-.5, len(EPS)), minor=True); a.set_yticks(np.arange(-.5, len(C)), minor=True); a.grid(which="minor", color="white", lw=1.5); a.tick_params(which="minor", length=0)
a.legend(handles=[Patch(color=TEAL, label="reported"), Patch(color="#eef3f5", label="not reported"), Patch(color=GOLD, label="not assessed")], fontsize=7.5, loc="upper center", bbox_to_anchor=(.5, -.42), ncols=3, frameon=False); panel(a, "A", "Endpoints in the 16 Bangladeshi preparation papers", grid=None)
a = fig.add_subplot(gs[1]); keys = [("In vitro EAC", "EAC in vitro"), ("In vivo EAC", "EAC in vivo"), ("Human cell line", "Human cell line"), ("Potency against tumour cells (IC50, ED50 or CC50)", "Tumour-cell potency"), ("Normal-cell control verified", "Normal-cell control"),
       ("Agglutination-inhibiting sugar named", "Inhibiting sugar named"), ("Sugar blocks cancer endpoint", "Sugar blocks cancer endpoint")]
tt = T2.set_index("Endpoint"); pb = [100 * int(tt.loc[k, "Bangladeshi preparation papers (n=16), reported"].split("/")[0]) / 16 for k, _ in keys]; po = [100 * int(tt.loc[k, "Independent-group papers (n=13), registry record"].split("/")[0]) / 13 for k, _ in keys]; y = np.arange(len(keys))[::-1]
a.barh(y + .18, pb, .34, color=TEAL, label="Bangladeshi preparations (n = 16)"); a.barh(y - .18, po, .34, color=ORANGE, label="Independent-group papers (n = 13, registry record)"); a.set_yticks(y, [l for _, l in keys], fontsize=8); a.set_xlabel("Papers reporting the endpoint (%)"); a.set_xlim(0, 105)
a.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(.45, -.14), frameon=False); panel(a, "B", "Coverage by cohort", grid="x")
nb = json.load(open(T / "eac_network_bias.json")); a = fig.add_subplot(gs[2])
vals = [100 * nb["registry_papers_with_network_author"] / nb["registry_candidate_papers"], 100 * nb["bd_eac_lectin_papers_with_network_author"] / nb["bd_eac_lectin_papers"], 87.7, 100 * nb["aggregate_self_citation_share"]]
labs = ["Indexed records with the focal author (20 of 46)", "Bangladeshi EAC papers with the focal author (18 of 18)", "Citation edges between network records (107 of 122)", "Outgoing references to network papers (17.5%; other denominator)"]
a.barh(range(4)[::-1], vals, color=[BLUE, BLUE, BLUE, MUTED]); a.set_yticks(range(4)[::-1], ["\n".join(__import__("textwrap").wrap(l, 28)) for l in labs], fontsize=7.5); a.set_xlabel("%"); a.set_xlim(0, 112)
for i, v in enumerate(vals):
    a.text(v + 1.5, 3 - i, f"{v:.0f}%" if v >= 99 else f"{v:.1f}%", va="center", fontsize=8)
panel(a, "C", "Concentration in one author network"); save_fig(fig, FIG, "fig_main_02_endpoint_evidence")

# ------------------------------------------------------------------ Figure 3
B = pd.read_csv(TAB / "homologue_filtered_blinded.csv"); SWp = pd.read_csv(TAB / "homologue_filtered_sweep.csv"); bands = pd.read_csv(TAB / "blinded_identity_bands.csv")
cols = {"MMseqs2": BLUE, "ESM-2": ORANGE, "Smith–Waterman": TEAL, "Composition cosine": MUTED, "HMM (reference-built)": PURPLE, "HMM (Pfam)": GOLD}
fig = plt.figure(figsize=(16, 9), layout="constrained"); gs = fig.add_gridspec(2, 3, width_ratios=[1, 1.15, 1])
a = fig.add_subplot(gs[0, 0]); b0 = B[B.scenario == "S0"].set_index("engine").loc[list(cols)]; y = np.arange(len(cols))[::-1]
a.errorbar(b0.auroc, y, xerr=[b0.auroc - b0.lo, b0.hi - b0.auroc], fmt="o", color=INK, ecolor=MUTED, capsize=3)
for yy, (e, c) in zip(y, cols.items()):
    a.scatter(b0.loc[e, "auroc"], yy, s=70, color=c, zorder=3)
a.axvline(.5, color=INK, ls=":", lw=1); a.set_yticks(y, list(cols), fontsize=8.5); a.set_xlabel("AUROC, 150 blinded queries (source-blocked 95%)"); a.set_xlim(.45, 1.02); panel(a, "A", "Engines with the existing reference", grid="x")
a = fig.add_subplot(gs[0, 1])
for e in ["MMseqs2", "ESM-2", "Smith–Waterman", "HMM (reference-built)", "Composition cosine"]:
    g = SWp[(SWp.scenario == "S0") & (SWp.engine == e)].sort_values("length"); a.plot(range(len(g)), g.auroc, "-o", ms=4, lw=1.6, color=cols[e], label=e)
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(range(8), [8, 10, 12, 15, 20, 25, 35, 50]); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC (1,200 peptides)"); a.legend(fontsize=7, loc="upper left"); panel(a, "B", "Peptide-length sweep", grid="both")
a = fig.add_subplot(gs[0, 2]); yy = 0; lab = []
for sc, mk in (("S0", "o"), ("S3", "s")):
    for e in ["ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]:
        r = B[(B.scenario == sc) & (B.engine == e)].iloc[0]; a.errorbar(r.d_vs_mmseqs, yy, xerr=[[r.d_vs_mmseqs - r.d_lo], [r.d_hi - r.d_vs_mmseqs]], fmt=mk, color=cols[e], capsize=3); lab.append(f"{e.replace(' (reference-built)', ' (ref.)')} {sc}"); yy -= 1
    yy -= .6
a.axvline(0, color=INK, lw=1); a.set_yticks([0 - i - (.6 if i >= 5 else 0) for i in range(10)], lab, fontsize=7.5); a.set_xlabel("AUROC difference from MMseqs2 (95% interval)"); panel(a, "C", "Paired differences (S0 circles, S3 squares)", grid="x")
a = fig.add_subplot(gs[1, 0]); bb = bands.set_index("band").loc[["< 30%", "30–40%", "40–50%", "≥ 50%"]]; x = np.arange(4); a.bar(x - .2, bb.Lectins, .4, color=TEAL, label="lectin sources"); a.bar(x + .2, bb.Decoys, .4, color=ORANGE, label="decoy sources")
a.set_xticks(x, bb.index); a.set_xlabel("Best local identity to the reference"); a.set_ylabel("Sources (of 25)"); a.legend(fontsize=8); panel(a, "D", "Reference audit: homologues remain")
a = fig.add_subplot(gs[1, 1]); eng = ["MMseqs2", "ESM-2", "Smith–Waterman", "HMM (reference-built)"]; dd = pd.read_csv(TAB / "decoy_audit_sensitivity.csv"); x = np.arange(len(eng)); w = .18
for k, (sc, grp, sh) in enumerate((("S0", "all decoys", .35), ("S0", "excluding ambiguous decoys", .6), ("S3", "excluding ambiguous decoys", .85))):
    v = [dd[(dd.scenario == sc) & (dd.group == grp) & (dd.engine == e)].auroc.iloc[0] for e in eng]; a.bar(x + (k - 1) * w, v, w, color=[BLUE, TEAL, PURPLE][k], alpha=.9, label=f"{sc}, {grp}")
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(x, ["MMseqs2", "ESM-2", "Smith–\nWaterman", "HMM\n(reference)"], fontsize=8.5); a.set_ylim(.5, 1.16); a.set_ylabel("AUROC"); a.legend(fontsize=7, loc="upper left", ncols=1); panel(a, "E", "Five chitinase decoys and homologue filtering")
a = fig.add_subplot(gs[1, 2]); SH = pd.read_csv(TAB / "shuffled_peptide_controls.csv")
for e in ["MMseqs2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)"]:
    g = SH[SH.engine == e].sort_values("length"); a.plot(range(len(g)), g.auroc_shuffled, "-s", ms=4, lw=1.5, color=cols[e], label=e)
a.axhline(.5, color=INK, ls=":", lw=1); a.set_xticks(range(8), [8, 10, 12, 15, 20, 25, 35, 50]); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC of shuffled peptides"); a.set_ylim(.4, .85); a.legend(fontsize=7, loc="upper left"); panel(a, "F", "Shuffled-residue controls", grid="both")
save_fig(fig, FIG, "fig_main_03_sequence_recognition")

# ------------------------------------------------------------------ Figure 4
U = pd.read_csv(TAB / "peptide_uniqueness_proteome.csv"); ax3 = pd.read_csv(TAB / "three_axis_prioritisation.csv")
fig = plt.figure(figsize=(16, 8.6), layout="constrained"); gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1])
ca = U.Candidate.tolist(); x = np.arange(len(ca))
a = fig.add_subplot(gs[0, 0]); a.bar(x - .2, U["Sequence-unique, atlas (%)"], .4, color=BLUE, label="vs 745-entry lectin collection"); a.bar(x + .2, U["Sequence-unique, proteome (%)"], .4, color=TEAL, label="vs species or relative proteome")
a.set_xticks(x, ca, rotation=45, ha="right", fontsize=8); a.set_ylabel("Tryptic peptides absent from all other proteins (%)"); a.set_ylim(0, 122); a.legend(fontsize=7.5, loc="upper center", ncols=2, frameon=False); panel(a, "A", "Sequence uniqueness (tandem-MS identification)")
a = fig.add_subplot(gs[0, 1]); a.bar(x, U["Coverage by sequence-unique peptides (%)"], color=PURPLE); a.set_xticks(x, ca, rotation=45, ha="right", fontsize=8); a.set_ylabel("Sequence covered by unique peptides (%)"); panel(a, "B", "Coverage of the candidate sequence")
a = fig.add_subplot(gs[1, 0]); m = U["Best competitor: peptide masses matched (of candidate peptides)"].str.extract(r"(\d+) of (\d+)").astype(int); frac = 100 * m[0] / m[1]
a.bar(x, frac, color=[RED if f > 40 else GOLD for f in frac]); a.set_xticks(x, ca, rotation=45, ha="right", fontsize=8); a.set_ylabel("Best competing protein: candidate peptide\nmasses matched at ±10 ppm (%)")
for i, (s, t) in enumerate(zip(m[0], m[1])):
    a.text(i, frac.iloc[i] + 1.5, f"{s}/{t}", ha="center", fontsize=7)
panel(a, "C", "Mass-fingerprint competitors (paralogues in red)")
a = fig.add_subplot(gs[1, 1]); a.axis("off"); order = ax3.assign(_o=ax3["Verification priority"].map({"high": 0, "medium": 1, "low": 2, "none": 3})).sort_values(["_o", "Biological evidence"], ascending=[True, False]).reset_index(drop=True)
colr = {"high": RED, "medium": GOLD, "low": LIGHT, "none": LIGHT}
SHORT = {"confirm that": "confirm the construct is the assayed protein", "link a datab": "link a sequence to the preparation (PMF or sequencing)", "match the pa": "match partial peptide data to a full sequence", "identify the": "identify the protein (de novo sequencing)"}
a.text(0, 1.02, "Candidate", fontsize=8, fontweight="bold"); a.text(.14, 1.02, "R/P", fontsize=8, fontweight="bold"); a.text(.26, 1.02, "Grade", fontsize=8, fontweight="bold"); a.text(.38, 1.02, "Verification priority and step", fontsize=8, fontweight="bold")
for i, r in order.iterrows():
    yy = .97 - i * .058; a.add_patch(plt.Rectangle((.36, yy - .028), .015, .05, color=colr[r["Verification priority"]], transform=a.transAxes)); a.text(0, yy, r.Candidate.replace("KRL2", "KRL-2"), fontsize=8, va="center"); a.text(.14, yy, f"{r['Resource axis']}/{r['Preparation axis']}", fontsize=8, va="center")
    a.text(.26, yy, r.Grade, fontsize=8, va="center"); a.text(.38, yy, f"{r['Verification priority']}: " + SHORT[r["Verification step"][:12]], fontsize=7.5, va="center", color=MUTED)
a.set_xlim(0, 1.0); a.set_ylim(0, 1.05); panel(a, "D", "Preparation-verification priority", grid=None)
save_fig(fig, FIG, "fig_main_04_peptide_identification")
print("figures written")
