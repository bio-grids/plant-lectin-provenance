"""Publication figures with new plot types, all drawn from saved tables.

fig_01  alluvial of resource tier -> preparation tier + molecular-mass ledger (dumbbells on a log axis)
fig_02  endpoint dot matrix with marginals, cohort lollipops, unit charts of author-network concentration
fig_03  homologue-filter slope chart, engine x length heat map, paired differences, identity pyramid
fig_04  candidate dashboard (uniqueness dumbbell, coverage, competitor lollipop, verification priority)
fig_05  rank uncertainty: range dumbbells and the readiness-by-evidence plane

Run (repo root, md-analysis image):
  docker run --rm -u $(id -u):$(id -g) -v $PWD:/workspace -w /workspace firesimulations/md-analysis:2.11.0-r1 \
      python lectin_provenance/src/analyses/publication_figures.py
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "figure_style"))
import pubstyle as ps  # noqa: E402

ps.apply()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

STUDY = ROOT / "lectin_provenance"
TAB, TAB0 = STUDY / "outputs/article_tables", STUDY / "outputs/tables"
FIG = STUDY / "outputs/figures"
OI = ps.OI
TEAL, BLUE, ORANGE, RED, PURPLE, GOLD = OI["green"], OI["blue"], OI["orange"], OI["vermillion"], OI["purple"], "#B08D1E"
ENG = {"MMseqs2": OI["blue"], "ESM-2": OI["vermillion"], "Smith–Waterman": OI["green"], "Composition cosine": "#6b7280", "HMM (reference-built)": OI["purple"], "HMM (Pfam)": GOLD}


def rd(name: str, base: Path = TAB):
    return list(csv.DictReader((base / name).open(encoding="utf-8")))


def smooth(t):
    return t * t * (3 - 2 * t)


# ---------------------------------------------------------------- Figure 1
def fig1():
    rows = rd("two_axis_classification.csv")
    master = {r["Lectin"]: r for r in rd("dossier_master.csv")}
    Rn = {"R0": "no sequence", "R1": "sequence", "R2": "predicted structure", "R3": "experimental structure"}
    Pn = {"P0": "unresolved", "P1": "species", "P2": "biochemical", "P3": "partial sequence", "P4": "construct-resolved"}
    Rs, Ps_ = ["R3", "R2", "R1", "R0"], ["P4", "P3", "P2", "P1", "P0"]
    cnt = {}
    for r in rows:
        cnt[(r["Resource axis"], r["Preparation axis"])] = cnt.get((r["Resource axis"], r["Preparation axis"]), 0) + 1
    tot_r = {r: sum(v for (a, _), v in cnt.items() if a == r) for r in Rs}
    tot_p = {p: sum(v for (_, b), v in cnt.items() if b == p) for p in Ps_}
    N = len(rows)
    gap = 0.9
    rcol = {"R3": OI["blue"], "R2": OI["sky"], "R1": OI["green"], "R0": OI["orange"]}

    fig = plt.figure(figsize=(ps.W2, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.5, left=0.02, right=0.99, top=0.9, bottom=0.2)
    ax = fig.add_subplot(gs[0, 0])
    ps.panel(ax, "a", 0.0, 1.03)
    ax.set_title("Where each dossier sits on the two evidence axes", pad=10, loc="left", x=0.05)
    # node positions (top to bottom)
    def layout(tiers, tot):
        y, pos = 0.0, {}
        for t in tiers:
            pos[t] = (y, y + tot[t])
            y += tot[t] + gap
        return pos
    pr, pp = layout(Rs, tot_r), layout(Ps_, tot_p)
    H = max(pr[Rs[-1]][1], pp[Ps_[-1]][1])
    off_r = {r: pr[r][0] for r in Rs}
    off_p = {p: pp[p][0] for p in Ps_}
    xl, xr, w = 0.0, 1.0, 0.06
    # stack ribbons: order within a node by the opposite tier order
    for r in Rs:
        for p in Ps_:
            c = cnt.get((r, p), 0)
            if not c:
                continue
            y0, y1 = off_r[r], off_p[p]
            off_r[r] += c
            off_p[p] += c
            t = np.linspace(0, 1, 60)
            s = smooth(t)
            xs = xl + w + t * (xr - w - (xl + w))
            top = y0 + (y1 - y0) * s
            ax.fill_between(xs, top, top + c, color=rcol[r], alpha=0.42, lw=0)
            ax.plot(xs, top, color=rcol[r], lw=0.4, alpha=0.8)
            ax.plot(xs, top + c, color=rcol[r], lw=0.4, alpha=0.8)
            ax.text((xl + xr) / 2, (y0 + y1) / 2 + c / 2, str(c), fontsize=5.8, ha="center", va="center", color=ps.INK, fontweight="bold") if c >= 2 else None
    for r in Rs:
        a, b = pr[r]
        ax.add_patch(Rectangle((xl, a), w, b - a, fc=rcol[r], ec="white", lw=0.8))
        ax.text(xl - 0.03, (a + b) / 2, f"{r}  {ps.two_line(Rn[r], 12)}", ha="right", va="center", fontsize=6.3)
        ax.text(xl + w / 2, (a + b) / 2, str(tot_r[r]), ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
    for p in Ps_:
        a, b = pp[p]
        ax.add_patch(Rectangle((xr - w, a), w, b - a, fc=ps.INK, ec="white", lw=0.8))
        ax.text(xr + 0.03, (a + b) / 2, f"{p}  {ps.two_line(Pn[p], 12)}", ha="left", va="center", fontsize=6.3)
        ax.text(xr - w / 2, (a + b) / 2, str(tot_p[p]), ha="center", va="center", fontsize=6, color="white", fontweight="bold")
    ax.text(xl + w / 2, -0.9, "Best molecular resource\nfor the species protein", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    ax.text(xr - w / 2, -0.9, "Is the assayed preparation\nthis protein?", ha="center", va="bottom", fontsize=6.4, fontweight="bold")
    ax.set_xlim(-0.42, 1.42)
    ax.set_ylim(H + 0.5, -2.8)
    ax.axis("off")
    ax.text(0.5, H + 0.2, f"{N} dossiers; ribbon width = number of dossiers", ha="center", va="top", fontsize=5.8, color=ps.MUTED)

    # b: mass ledger. Values are transcribed from the identity-conflict table;
    # DLL-II values are read from the two-axis table's preparation-basis text (MS 30.746/28.815, crystal 31.141/29.851 kDa).
    ledger = [("DLL-II α subunit", 30.746, [31.141], "mass spectrometry", "crystal"), ("DLL-II β subunit", 28.815, [29.851], "mass spectrometry", "crystal"),
              ("TCSL seed lectin", 56.0, [41.0, 22.0], "assayed preparation", "earlier subunit report"), ("MOSL seed lectin", 17.0, [4.6], "assayed preparation", "linked structure 5WUZ"),
              ("AML", 11.0, [29.7], "assayed preparation", "cDNA precursor"), ("KRL vs KRL-2", 29.0, [21.0], "KRL (SDS-PAGE)", "KRL-2"), ("TDSL", 57.0, [37.0, 24.0], "assayed preparation", "earlier subunit report")]
    ax = fig.add_subplot(gs[0, 1])
    ps.panel(ax, "b", -0.3, 1.03)
    ax.set_title("Reported masses disagree", pad=10, loc="left")
    for i, (lab, a, others, la, lb) in enumerate(ledger):
        y = len(ledger) - 1 - i
        for o in others:
            ax.plot([a, o], [y, y], color="#cbd5e1", lw=1.6, solid_capstyle="round", zorder=1)
            ax.scatter(o, y, s=26, facecolor="white", edgecolor=RED, lw=1.2, zorder=3)
        ax.scatter(a, y, s=30, color=BLUE, zorder=4, edgecolor="white", lw=0.5)
        far = max(others, key=lambda o: abs(np.log(o / a)))
        ratio = max(a, far) / min(a, far)
        ax.text(max([a] + others) * 1.1, y, f"×{ratio:.1f}" if ratio > 1.15 else "glycoform Δ", fontsize=5.6, va="center", color=ps.MUTED)
    ax.set_yticks(range(len(ledger)))
    ax.set_yticklabels([l[0] for l in ledger][::-1])
    ax.set_xscale("log")
    ax.set_xlim(3.5, 130)
    ax.set_xticks([5, 10, 20, 50])
    ax.set_xticklabels(["5", "10", "20", "50"])
    ax.set_xlabel("Molecular mass (kDa, log scale)")
    ps.grid(ax, "x")
    ax.legend(handles=[Line2D([], [], marker="o", color=BLUE, ls="", ms=5, label="assayed preparation"), Line2D([], [], marker="o", mfc="white", mec=RED, color=RED, ls="", ms=5, label="linked sequence, structure or earlier report")],
              loc="upper center", bbox_to_anchor=(0.45, -0.2), fontsize=5.8, ncol=1)
    ps.save(fig, FIG, "fig_01_evidence_alluvial_and_mass_ledger")


# ---------------------------------------------------------------- Figure 2
def fig2():
    import re

    C = rd("adjudication_consensus.csv", STUDY / "adjudication")
    EPS = [("EAC in vitro", "eac_in_vitro"), ("EAC in vivo", "eac_in_vivo"), ("Human cell line", "human_cell_lines"), ("Tumour-cell potency", "potency_tumour"), ("Brine-shrimp LC50", "brine_shrimp_lc50"),
           ("Normal-animal comparison", "normal_animal_comparison"), ("Normal-cell control", "normal_cell_control"), ("Inhibiting sugar named", "inhibiting_sugars"), ("Sugar blocks cancer endpoint", "sugar_blocks_cancer_endpoint")]
    M = np.array([[{"NF": 0, "R": 1, "NA": 2}[r[c]] for _, c in EPS] for r in C])
    order = np.argsort(-(M == 1).sum(1), kind="stable")
    M = M[order]
    names = [C[i]["candidate"] for i in order]
    nb = json.load(open(TAB0 / "eac_network_bias.json"))
    T2 = {r["Endpoint"]: r for r in rd("endpoint_completeness.csv")}

    fig = plt.figure(figsize=(ps.W2, 4.8))
    gs = fig.add_gridspec(2, 3, width_ratios=[1.25, 1.0, 0.8], height_ratios=[0.18, 1], wspace=1.0, hspace=0.04, left=0.07, right=0.99, top=0.9, bottom=0.2)
    ax = fig.add_subplot(gs[1, 0])
    ps.panel(ax, "a", -0.22, 1.2)
    nr, nc = M.shape
    for i in range(nr):
        for j in range(nc):
            v = M[i, j]
            if v == 1:
                ax.scatter(j, i, s=34, color=TEAL, zorder=3)
            elif v == 2:
                ax.scatter(j, i, s=30, marker="D", color=GOLD, zorder=3)
            else:
                ax.scatter(j, i, s=10, facecolor="white", edgecolor="#cbd5e1", lw=0.8, zorder=2)
    for i in range(nr):
        ax.axhline(i, color="#f1f5f9", lw=0.8, zorder=0)
    ax.set_xlim(-0.6, nc - 0.4)
    ax.set_ylim(nr - 0.4, -0.6)
    ax.set_yticks(range(nr))
    ax.set_yticklabels(names)
    ax.set_xticks(range(nc))
    ax.set_xticklabels([ps.two_line(e, 11) for e, _ in EPS], fontsize=5.6, rotation=90, ha="center", va="top")
    ax.tick_params(length=0)
    for s in ("left", "bottom"):
        ax.spines[s].set_visible(False)
    # right marginal: endpoints per paper
    axm = ax.inset_axes([1.03, 0, 0.14, 1], sharey=ax)
    axm.barh(range(nr), (M == 1).sum(1), color=TEAL, height=0.6)
    axm.set_xlim(0, 9)
    axm.axis("off")
    for i, v in enumerate((M == 1).sum(1)):
        axm.text(v + 0.3, i, str(v), va="center", fontsize=5.4, color=ps.MUTED)
    # top marginal: % reported per endpoint
    axt = fig.add_subplot(gs[0, 0], sharex=ax)
    pct = (M == 1).mean(0) * 100
    axt.bar(range(nc), pct, color=TEAL, width=0.6)
    for j, v in enumerate(pct):
        axt.text(j, v + 6, f"{v:.0f}", ha="center", fontsize=5.4, color=ps.MUTED)
    axt.set_ylim(0, 130)
    axt.axis("off")
    axt.set_title("Endpoints in the 16 Bangladeshi papers (% reporting above)", pad=2, fontsize=6.6, loc="left")
    ax.legend(handles=[Line2D([], [], marker="o", color=TEAL, ls="", ms=5, label="reported"), Line2D([], [], marker="o", mfc="white", mec="#cbd5e1", color="#cbd5e1", ls="", ms=4, label="not reported"),
                       Line2D([], [], marker="D", color=GOLD, ls="", ms=4.5, label="not assessed")], loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=3, fontsize=5.8)

    # b: paired lollipops (Bangladeshi vs independent)
    ax = fig.add_subplot(gs[:, 1])
    ps.panel(ax, "b", -0.28, 1.02)
    keys = [("In vitro EAC", "EAC in vitro"), ("In vivo EAC", "EAC in vivo"), ("Human cell line", "Human cell line"), ("Potency against tumour cells (IC50, ED50 or CC50)", "Tumour-cell potency"),
            ("Normal-cell control verified", "Normal-cell control"), ("Agglutination-inhibiting sugar named", "Inhibiting sugar named"), ("Sugar blocks cancer endpoint", "Sugar blocks cancer endpoint")]
    kb, ki = "Bangladeshi preparation papers (n=16), reported", "Independent-group papers (n=13), registry record"
    y = np.arange(len(keys))[::-1]
    for yy, (k, lab) in zip(y, keys):
        b = int(T2[k][kb].split("/")[0]) / 16 * 100
        o = int(T2[k][ki].split("/")[0]) / 13 * 100
        ax.plot([b, o], [yy, yy], color="#cbd5e1", lw=1.6, zorder=1)
        ax.scatter(b, yy, s=32, color=TEAL, zorder=3, edgecolor="white", lw=0.5)
        ax.scatter(o, yy, s=32, color=ORANGE, zorder=3, edgecolor="white", lw=0.5)
    ax.set_yticks(y)
    ax.set_yticklabels([ps.two_line(l, 17) for _, l in keys])
    ax.set_xlim(-5, 105)
    ax.set_xlabel("Papers reporting the endpoint (%)")
    ax.set_title("Two cohorts, different questions", pad=10, loc="left")
    ps.grid(ax, "x")
    ax.legend(handles=[Line2D([], [], marker="o", color=TEAL, ls="", ms=5, label="Bangladeshi preparations (n = 16)"), Line2D([], [], marker="o", color=ORANGE, ls="", ms=5, label="independent-group papers (n = 13)")],
              loc="upper center", bbox_to_anchor=(0.45, -0.17), fontsize=5.8, ncol=1)

    # c: unit charts. 20/46 and 18/18 come from the network audit; 107/122 is the citation-graph edge count.
    units = [("Indexed records\nwith the focal author", nb["registry_papers_with_network_author"], nb["registry_candidate_papers"], 23),
             ("Bangladeshi EAC papers\nwith the focal author", nb["bd_eac_lectin_papers_with_network_author"], nb["bd_eac_lectin_papers"], 9),
             ("Citation edges between\nnetwork records", 107, 122, 17)]
    sub = gs[:, 2].subgridspec(3, 1, hspace=0.55)
    for k, (lab, a, b, ncol_) in enumerate(units):
        axc = fig.add_subplot(sub[k])
        if k == 0:
            ps.panel(axc, "c", -0.1, 1.25)
        nrow = int(np.ceil(b / ncol_))
        for q in range(b):
            r_, c_ = divmod(q, ncol_)
            axc.add_patch(Rectangle((c_, -r_), 0.78, 0.78, fc=BLUE if q < a else "#e2e8f0", ec="none"))
        axc.set_xlim(-0.2, ncol_ + 0.2)
        axc.set_ylim(-nrow + 0.4, 1.1)
        axc.set_aspect("equal")
        axc.axis("off")
        axc.set_title(f"{lab}: {a} of {b} ({a / b * 100:.0f}%)", fontsize=6.2, loc="left", pad=3)
    ps.save(fig, FIG, "fig_02_endpoint_matrix_and_concentration")


# ---------------------------------------------------------------- Figure 3
def fig3():
    B = rd("homologue_filtered_blinded.csv")
    SW = rd("homologue_filtered_sweep.csv")
    bands = rd("blinded_identity_bands.csv")
    engines = ["MMseqs2", "ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
    fig = plt.figure(figsize=(ps.W2, 4.7))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.05], height_ratios=[1, 1], hspace=0.62, wspace=0.42, left=0.08, right=0.99, top=0.93, bottom=0.1)

    ax = fig.add_subplot(gs[0, 0])
    ps.panel(ax, "a", -0.2, 1.05)
    xs = {"S0": 0, "S2": 1, "S3": 2}
    ends = []
    for e in engines:
        pts = sorted([(xs[r["scenario"]], float(r["auroc"]), float(r["lo"]), float(r["hi"])) for r in B if r["engine"] == e])
        if not pts:
            continue
        ax.fill_between([p[0] for p in pts], [p[2] for p in pts], [p[3] for p in pts], color=ENG[e], alpha=0.07, lw=0)
        ax.plot([p[0] for p in pts], [p[1] for p in pts], "-o", color=ENG[e], lw=1.5, ms=4)
        ends.append((pts[-1][1], e))
    ends.sort()
    ys_ = [v for v, _ in ends]
    for i in range(1, len(ys_)):
        ys_[i] = max(ys_[i], ys_[i - 1] + 0.032)
    for (v, e), yl in zip(ends, ys_):
        ax.text(2.08, yl, e.replace(" (reference-built)", " (ref.)"), fontsize=5.4, va="center", color=ENG[e])
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["S0\nexisting reference", "S2\nhigh-identity\nhomologues removed", "S3\nhomologous domains\nremoved"], fontsize=5.8)
    ax.set_xlim(-0.2, 2.75)
    ax.set_ylim(0.5, 1.02)
    ax.set_ylabel("AUROC, 150 blinded queries")
    ax.set_title("Removing homologues from the reference", pad=6, loc="left", fontsize=7)
    ps.grid(ax, "y")

    ax = fig.add_subplot(gs[0, 1])
    ps.panel(ax, "b", -0.12, 1.05)
    lens = ["8", "10", "12", "15", "20", "25", "35", "50"]
    eng_h = ["MMseqs2", "ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
    Z = np.full((len(eng_h), len(lens)), np.nan)
    Lo = np.full_like(Z, np.nan)
    for r in SW:
        if r["scenario"] == "S0" and r["engine"] in eng_h and r["length"] in lens:
            Z[eng_h.index(r["engine"]), lens.index(r["length"])] = float(r["auroc"])
            Lo[eng_h.index(r["engine"]), lens.index(r["length"])] = float(r["lo"])
    im = ax.imshow(Z, cmap="viridis", vmin=0.45, vmax=1.0, aspect="auto")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            if not np.isnan(Z[i, j]):
                ax.text(j, i, f"{Z[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=5.2, color="white" if Z[i, j] < 0.75 else ps.INK, fontweight="bold" if Lo[i, j] > 0.5 else "regular")
    ax.set_xticks(range(len(lens)))
    ax.set_xticklabels(lens)
    ax.set_yticks(range(len(eng_h)))
    ax.set_yticklabels([ps.two_line(e, 14) for e in eng_h], fontsize=5.8)
    ax.set_xlabel("Peptide length (residues)")
    ax.set_title("Short peptides: what each engine can still see", pad=6, loc="left", fontsize=7)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-0.5, len(lens), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(eng_h), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.8)
    ax.tick_params(which="minor", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
    cb.set_label("AUROC (bold: interval above 0.5)", fontsize=5.8)
    cb.ax.tick_params(labelsize=5.4)
    cb.outline.set_visible(False)

    ax = fig.add_subplot(gs[1, 0])
    ps.panel(ax, "c", -0.2, 1.05)
    names = ["ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
    k = 0
    ticks = []
    for e in names:
        for sc, mk, off in (("S0", "o", 0.17), ("S3", "s", -0.17)):
            r = next((x for x in B if x["engine"] == e and x["scenario"] == sc and x["d_vs_mmseqs"] != ""), None)
            if r:
                d, lo, hi = float(r["d_vs_mmseqs"]), float(r["d_lo"]), float(r["d_hi"])
                ax.plot([lo, hi], [k + off, k + off], color=ENG[e], lw=1.5, solid_capstyle="butt")
                ax.scatter(d, k + off, marker=mk, s=22, color=ENG[e] if sc == "S0" else "white", edgecolor=ENG[e], lw=1.1, zorder=3)
        ticks.append(k)
        k += 1
    ax.axvline(0, color=ps.INK, lw=0.6)
    ax.set_yticks(ticks)
    ax.set_yticklabels([ps.two_line(n, 14) for n in names], fontsize=5.8)
    ax.invert_yaxis()
    ax.set_xlabel("AUROC difference from MMseqs2 (95% interval)")
    ax.set_title("Paired differences", pad=6, loc="left", fontsize=7)
    ax.legend(handles=[Line2D([], [], marker="o", color=ps.MUTED, ls="", ms=4.5, label="S0 existing reference"), Line2D([], [], marker="s", mfc="white", mec=ps.MUTED, color=ps.MUTED, ls="", ms=4.5, label="S3 domains removed")],
              loc="lower left", fontsize=5.6)
    ps.grid(ax, "x")

    ax = fig.add_subplot(gs[1, 1])
    ps.panel(ax, "d", -0.12, 1.05)
    bl = [b["band"] for b in bands]
    dec = np.array([int(b["Decoys"]) for b in bands])
    lec = np.array([int(b["Lectins"]) for b in bands])
    y = np.arange(len(bl))[::-1]
    ax.barh(y, -dec, color=RED, height=0.62, alpha=0.85)
    ax.barh(y, lec, color=TEAL, height=0.62, alpha=0.9)
    for yy, d, l in zip(y, dec, lec):
        ax.text(-d - 0.4, yy, str(d), ha="right", va="center", fontsize=5.8, color=RED)
        ax.text(l + 0.4, yy, str(l), ha="left", va="center", fontsize=5.8, color=TEAL)
    ax.axvline(0, color=ps.INK, lw=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(bl)
    ax.set_xlim(-12, 21)
    ax.set_xticks([-10, -5, 0, 5, 10, 15, 20])
    ax.set_xticklabels(["10", "5", "0", "5", "10", "15", "20"])
    ax.set_xlabel("Sources (of 25 each)")
    ax.set_ylabel("Best local identity\nto the reference")
    ax.set_title("Reference audit: homologues remain", pad=6, loc="left", fontsize=7)
    ax.legend(handles=[Patch(fc=RED, alpha=0.85, label="decoy sources"), Patch(fc=TEAL, alpha=0.9, label="lectin sources")], loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2, fontsize=5.8)
    ps.save(fig, FIG, "fig_03_sequence_recognition")


# ---------------------------------------------------------------- Figure 4
def fig4():
    U = rd("peptide_uniqueness_proteome.csv")
    PR = {r["Candidate"]: r for r in rd("three_axis_prioritisation.csv")}
    alias = {"DLLII": "DLL-II", "CPL": "CPL", "PEA": "PEA", "KRL2": "KRL-2"}
    rows = []
    for u in U:
        c = u["Candidate"]
        m = u["Best competitor: peptide masses matched (of candidate peptides)"]
        a, b = (int(x) for x in m.split(" of "))
        rows.append({"c": c, "atlas": float(u["Sequence-unique, atlas (%)"]), "prot": float(u["Sequence-unique, proteome (%)"]), "cov": float(u["Coverage by sequence-unique peptides (%)"]),
                     "comp": 100 * a / b, "frac": m, "pr": PR.get(alias.get(c, c), {})})
    rows.sort(key=lambda r: (-r["cov"]))
    n = len(rows)
    y = np.arange(n)[::-1]
    fig = plt.figure(figsize=(ps.W2, 5.0))
    gs = fig.add_gridspec(1, 4, width_ratios=[1.05, 0.85, 0.85, 1.45], wspace=0.12, left=0.07, right=0.99, top=0.9, bottom=0.09)
    a1 = fig.add_subplot(gs[0, 0])
    ps.panel(a1, "a", -0.32, 1.03)
    for yy, r in zip(y, rows):
        a1.plot([r["atlas"], r["prot"]], [yy, yy], color="#cbd5e1", lw=2.0, zorder=1)
        a1.scatter(r["atlas"], yy, s=26, color=BLUE, zorder=3, edgecolor="white", lw=0.5)
        a1.scatter(r["prot"], yy, s=26, color=TEAL, zorder=3, edgecolor="white", lw=0.5)
    a1.set_yticks(y)
    a1.set_yticklabels([r["c"] for r in rows])
    a1.set_xlim(0, 108)
    a1.set_xlabel("Tryptic peptides absent from\nall other proteins (%)")
    a1.set_title("Sequence uniqueness", pad=6, loc="left")
    ps.grid(a1, "x")
    a1.legend(handles=[Line2D([], [], marker="o", color=BLUE, ls="", ms=4.5, label="745-entry lectin collection"), Line2D([], [], marker="o", color=TEAL, ls="", ms=4.5, label="species or relative proteome")], loc="upper center", bbox_to_anchor=(0.5, -0.1), fontsize=5.6)
    a2 = fig.add_subplot(gs[0, 1], sharey=a1)
    ps.panel(a2, "b", -0.08, 1.03)
    cmap = plt.get_cmap("Purples")
    a2.barh(y, [r["cov"] for r in rows], color=[cmap(0.35 + 0.6 * r["cov"] / 100) for r in rows], height=0.66)
    for yy, r in zip(y, rows):
        a2.text(r["cov"] + 1.5, yy, f"{r['cov']:.0f}", va="center", fontsize=5.6, color=ps.MUTED)
    a2.set_xlim(0, 112)
    a2.set_xlabel("Sequence covered by\nunique peptides (%)")
    a2.set_title("Coverage", pad=6, loc="left")
    a2.tick_params(labelleft=False)
    ps.grid(a2, "x")
    a3 = fig.add_subplot(gs[0, 2], sharey=a1)
    ps.panel(a3, "c", -0.08, 1.03)
    for yy, r in zip(y, rows):
        col = RED if r["comp"] >= 50 else GOLD
        a3.hlines(yy, 0, r["comp"], color=col, lw=2.0, alpha=0.7)
        a3.scatter(r["comp"], yy, s=30, color=col, zorder=3, edgecolor="white", lw=0.5)
        a3.text(r["comp"] + 5, yy, r["frac"].replace(" of ", "/"), va="center", fontsize=5.4, color=ps.MUTED)
    a3.axvline(50, color=ps.MUTED, lw=0.6, ls=(0, (3, 3)))
    a3.set_xlim(0, 112)
    a3.set_xlabel("Candidate masses matched by\nthe best competitor (%)")
    a3.set_title("Mass-fingerprint rival", pad=6, loc="left")
    a3.tick_params(labelleft=False)
    ps.grid(a3, "x")
    a4 = fig.add_subplot(gs[0, 3], sharey=a1)
    ps.panel(a4, "d", -0.02, 1.03)
    a4.set_xlim(0, 1)
    a4.axis("off")
    a4.set_title("Preparation-verification priority", pad=6, loc="left")
    chip = {"high": RED, "medium": GOLD, "low": "#9ca3af"}
    for yy, r in zip(y, rows):
        p = r["pr"]
        if not p:
            a4.text(0.02, yy, "reference construct; no verification needed", va="center", fontsize=5.6, color=ps.MUTED)
            continue
        a4.add_patch(Rectangle((0.0, yy - 0.33), 0.03, 0.66, fc=chip.get(p["Verification priority"], "#9ca3af"), ec="none"))
        a4.text(0.05, yy, f"{p['Resource axis']}/{p['Preparation axis']}", va="center", fontsize=5.6, fontweight="bold")
        a4.text(0.19, yy, p["Grade"], va="center", fontsize=5.6)
        step = p["Verification step"].split(" (")[0]
        a4.text(0.3, yy, ps.two_line(step, 44), va="center", fontsize=5.0, color=ps.MUTED, linespacing=0.95)
    a4.text(0.05, n - 0.1, "R/P", fontsize=5.6, fontweight="bold", color=ps.MUTED)
    a4.text(0.185, n - 0.1, "Grade", fontsize=5.6, fontweight="bold", color=ps.MUTED)
    a4.text(0.3, n - 0.1, "Step that would resolve it", fontsize=5.6, fontweight="bold", color=ps.MUTED)
    a4.set_ylim(-0.7, n + 0.3)
    ps.save(fig, FIG, "fig_04_candidate_identification_dashboard")


# ---------------------------------------------------------------- Figure 5
def fig5():
    RS = {r["Candidate"]: r for r in rd("rank_stability.csv")}
    RG = {r["Candidate"]: r for r in rd("rank_scenario_range.csv")}
    TA = {r["Candidate"]: r for r in rd("three_axis_prioritisation.csv")}
    top6 = list(RG)[:6]
    fig = plt.figure(figsize=(ps.W2, 3.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[0.9, 0.9, 1.3], wspace=0.5, left=0.07, right=0.99, top=0.88, bottom=0.18)
    cols = [OI["blue"], OI["vermillion"], OI["green"], OI["orange"], OI["purple"], "#6b7280"]
    for k, (kind, lo_k, hi_k, w_k, j_k, ttl) in enumerate((("rank1", "Rank-1 min", "Rank-1 max", "Rank-1 % (weights)", "Rank-1 % (joint)", "Probability of ranking first"),
                                                           ("top2", "Top-2 min", "Top-2 max", "Top-2 % (weights)", "Top-2 % (joint)", "Probability of ranking in the top two"))):
        ax = fig.add_subplot(gs[0, k])
        ps.panel(ax, "ab"[k], -0.2, 1.05)
        for i, c in enumerate(top6):
            w, j = float(RS[c][w_k]) / 100, float(RS[c][j_k]) / 100
            lo, hi = float(RG[c][lo_k]), float(RG[c][hi_k])
            ax.fill_between([0, 1], [w, lo + 0.0], [w, hi], alpha=0.0)
            ax.plot([0, 1], [w, j], "-o", color=cols[i], lw=1.6, ms=4.5)
            ax.plot([1.35, 1.35], [lo, hi], color=cols[i], lw=3.5, alpha=0.35, solid_capstyle="butt")
            if w > 0.02:
                ax.text(-0.08, w, c.replace("KRL2", "KRL-2"), ha="right", va="center", fontsize=5.8, color=cols[i])
        ax.set_xticks([0, 1, 1.35])
        ax.set_xticklabels(["weights\nvaried", "weights, grades\nand identity", "range,\n48 scen."], fontsize=5.2)
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-0.02, 1.02)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticklabels(["0", "25%", "50%", "75%", "100%"])
        ax.set_title(ttl, pad=6, loc="left", fontsize=6.8)
        ps.grid(ax, "y")
    ax = fig.add_subplot(gs[0, 2])
    ps.panel(ax, "c", -0.15, 1.05)
    tcol = {"L1": TEAL, "L3": ORANGE, "L4": RED}
    ax.axvspan(0, 0.5, ymin=0, ymax=0.5, color="#f8fafc", zorder=0)
    ax.axvspan(0.5, 1.0, ymin=0.5, ymax=1.0, color="#ecfdf5", zorder=0)
    groups = {}
    for c, r in TA.items():
        groups.setdefault((round(float(r["Structural readiness"]) / 0.05), round(float(r["Biological evidence"]) / 0.05)), []).append(c)
    seen_y = {}
    for (gx, gy), cs in sorted(groups.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        side_ = seen_y.get(gy, 0)
        seen_y[gy] = side_ + 1
        for k_, c in enumerate(cs):
            r = TA[c]
            x, yv = float(r["Structural readiness"]) + 0.018 * (k_ - (len(cs) - 1) / 2), float(r["Biological evidence"])
            ax.scatter(x, yv, s=40, color=tcol[r["Legacy tier"]], edgecolor=ps.INK if r["Verification priority"] == "high" else "white", lw=1.4 if r["Verification priority"] == "high" else 0.5, zorder=3, alpha=0.95)
        xm = np.mean([float(TA[c]["Structural readiness"]) for c in cs])
        ym = np.mean([float(TA[c]["Biological evidence"]) for c in cs])
        ax.annotate(", ".join(c.replace("KRL2", "KRL-2") for c in cs), (xm, ym), xytext=(-3, 8 if side_ % 2 == 0 else -13), textcoords="offset points", ha="left", fontsize=5.2, color=ps.INK)
    jit = {}
    for c, r in []:
        x, yv = float(r["Structural readiness"]), float(r["Biological evidence"])
        key = (round(x, 2), round(yv, 2))
        n_ = jit.get(key, 0)
        jit[key] = n_ + 1
        ax.scatter(x + 0.012 * n_, yv + 0.012 * n_, s=48, color=tcol[r["Legacy tier"]], edgecolor=ps.INK if r["Verification priority"] == "high" else "white", lw=1.4 if r["Verification priority"] == "high" else 0.5, zorder=3, alpha=0.95)
        ax.annotate(c.replace("KRL2", "KRL-2"), (x + 0.012 * n_, yv + 0.012 * n_), xytext=(4, 3 - 5 * n_), textcoords="offset points", fontsize=5.4, color=ps.INK)
    ax.set_xlim(-0.05, 1.0)
    ax.set_ylim(0.1, 0.78)
    ax.set_xlabel("Structural readiness (0–1)")
    ax.set_ylabel("Biological evidence (0–1)")
    ax.set_title("Structure-ready and evidence-rich is a small corner", pad=6, loc="left", fontsize=6.8)
    ax.legend(handles=[Line2D([], [], marker="o", color=TEAL, ls="", ms=5, label="L1 structural counterpart"), Line2D([], [], marker="o", color=ORANGE, ls="", ms=5, label="L3 unlinked sequence"), Line2D([], [], marker="o", color=RED, ls="", ms=5, label="L4 sequence unresolved"),
                       Line2D([], [], marker="o", mfc="white", mec=ps.INK, color=ps.INK, ls="", ms=5, mew=1.4, label="outline: high verification priority")], loc="lower right", fontsize=5.4)
    ps.grid(ax, "both")
    ps.save(fig, FIG, "fig_05_rank_uncertainty_and_readiness")


# ---------------------------------------------------------------- Figure 3 (six panels)
def fig3():
    B = rd("homologue_filtered_blinded.csv")
    SW = rd("homologue_filtered_sweep.csv")
    bands = rd("blinded_identity_bands.csv")
    DS = rd("decoy_audit_sensitivity.csv")
    SH = rd("shuffled_peptide_controls.csv")
    engines = ["MMseqs2", "ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
    fig = plt.figure(figsize=(ps.W2, 5.6))
    gs = fig.add_gridspec(2, 3, hspace=0.62, wspace=0.55, left=0.07, right=0.985, top=0.94, bottom=0.1)

    ax = fig.add_subplot(gs[0, 0])
    ps.panel(ax, "a", -0.3, 1.06)
    xs = {"S0": 0, "S2": 1, "S3": 2}
    ends = []
    for e in engines:
        pts = sorted([(xs[r["scenario"]], float(r["auroc"]), float(r["lo"]), float(r["hi"])) for r in B if r["engine"] == e])
        if not pts:
            continue
        ax.fill_between([p_[0] for p_ in pts], [p_[2] for p_ in pts], [p_[3] for p_ in pts], color=ENG[e], alpha=0.07, lw=0)
        ax.plot([p_[0] for p_ in pts], [p_[1] for p_ in pts], "-o", color=ENG[e], lw=1.5, ms=3.8)
        ends.append((pts[-1][1], e))
    ends.sort()
    ys_ = [v for v, _ in ends]
    for i in range(1, len(ys_)):
        ys_[i] = max(ys_[i], ys_[i - 1] + 0.04)
    for (v, e), yl in zip(ends, ys_):
        ax.text(2.1, yl, e.replace(" (reference-built)", " (ref.)").replace("Smith–Waterman", "S–W").replace("Composition cosine", "Composition"), fontsize=5.2, va="center", color=ENG[e])
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["S0\nexisting", "S2\nhigh-identity\nremoved", "S3\ndomains\nremoved"], fontsize=5.4)
    ax.set_xlim(-0.2, 2.85)
    ax.set_ylim(0.5, 1.03)
    ax.set_ylabel("AUROC, 150 blinded queries")
    ax.set_title("Reference with homologues removed", pad=6, loc="left", fontsize=6.6)
    ps.grid(ax, "y")

    ax = fig.add_subplot(gs[0, 1])
    ps.panel(ax, "b", -0.12, 1.06)
    lens = ["8", "10", "12", "15", "20", "25", "35", "50"]
    Z = np.full((len(engines), len(lens)), np.nan)
    Lo = np.full_like(Z, np.nan)
    for r in SW:
        if r["scenario"] == "S0" and r["engine"] in engines and r["length"] in lens:
            Z[engines.index(r["engine"]), lens.index(r["length"])] = float(r["auroc"])
            Lo[engines.index(r["engine"]), lens.index(r["length"])] = float(r["lo"])
    im = ax.imshow(Z, cmap="viridis", vmin=0.45, vmax=1.0, aspect="auto")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            if not np.isnan(Z[i, j]):
                ax.text(j, i, f"{Z[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=4.8, color="white" if Z[i, j] < 0.75 else ps.INK, fontweight="bold" if Lo[i, j] > 0.5 else "regular")
    ax.set_xticks(range(len(lens)))
    ax.set_xticklabels(lens, fontsize=5.6)
    ax.set_yticks(range(len(engines)))
    ax.set_yticklabels([ps.two_line(e, 12) for e in engines], fontsize=5.4)
    ax.set_xlabel("Peptide length (residues)")
    ax.set_title("AUROC by peptide length", pad=6, loc="left", fontsize=6.6)
    ax.set_xticks(np.arange(-0.5, len(lens), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(engines), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.7)
    ax.tick_params(which="both", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.02)
    cb.ax.tick_params(labelsize=5)
    cb.outline.set_visible(False)

    ax = fig.add_subplot(gs[0, 2])
    ps.panel(ax, "c", -0.3, 1.06)
    names = ["ESM-2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)"]
    for k, e in enumerate(names):
        for sc, mk, off in (("S0", "o", 0.17), ("S3", "s", -0.17)):
            r = next((x for x in B if x["engine"] == e and x["scenario"] == sc and x["d_vs_mmseqs"] != ""), None)
            if r:
                d, lo, hi = float(r["d_vs_mmseqs"]), float(r["d_lo"]), float(r["d_hi"])
                ax.plot([lo, hi], [k + off, k + off], color=ENG[e], lw=1.4, solid_capstyle="butt")
                ax.scatter(d, k + off, marker=mk, s=18, color=ENG[e] if sc == "S0" else "white", edgecolor=ENG[e], lw=1.0, zorder=3)
    ax.axvline(0, color=ps.INK, lw=0.6)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([ps.two_line(n, 12) for n in names], fontsize=5.4)
    ax.invert_yaxis()
    ax.set_xlabel("AUROC difference from MMseqs2\n(95% interval)")
    ax.set_title("Paired differences", pad=6, loc="left", fontsize=6.6)
    ax.legend(handles=[Line2D([], [], marker="o", color=ps.MUTED, ls="", ms=4, label="S0"), Line2D([], [], marker="s", mfc="white", mec=ps.MUTED, color=ps.MUTED, ls="", ms=4, label="S3")], loc="lower left", fontsize=5.4, ncol=2)
    ps.grid(ax, "x")

    ax = fig.add_subplot(gs[1, 0])
    ps.panel(ax, "d", -0.3, 1.06)
    bl = [b["band"] for b in bands]
    dec = np.array([int(b["Decoys"]) for b in bands])
    lec = np.array([int(b["Lectins"]) for b in bands])
    y = np.arange(len(bl))[::-1]
    ax.barh(y, -dec, color=RED, height=0.62, alpha=0.85)
    ax.barh(y, lec, color=TEAL, height=0.62, alpha=0.9)
    for yy, d_, l_ in zip(y, dec, lec):
        ax.text(-d_ - 0.4, yy, str(d_), ha="right", va="center", fontsize=5.4, color=RED)
        ax.text(l_ + 0.4, yy, str(l_), ha="left", va="center", fontsize=5.4, color=TEAL)
    ax.axvline(0, color=ps.INK, lw=0.7)
    ax.set_yticks(y)
    ax.set_yticklabels(bl, fontsize=5.8)
    ax.set_xlim(-12, 21)
    ax.set_xticks([-10, -5, 0, 5, 10, 15, 20])
    ax.set_xticklabels(["10", "5", "0", "5", "10", "15", "20"], fontsize=5.6)
    ax.set_xlabel("Sources (of 25 each)")
    ax.set_ylabel("Best local identity\nto the reference")
    ax.set_title("Reference audit: homologues remain", pad=6, loc="left", fontsize=6.6)
    ax.legend(handles=[Patch(fc=RED, alpha=0.85, label="decoys"), Patch(fc=TEAL, alpha=0.9, label="lectins")], loc="upper right", bbox_to_anchor=(1.0, 0.45), fontsize=5.4)

    ax = fig.add_subplot(gs[1, 1])
    ps.panel(ax, "e", -0.3, 1.06)
    eng4 = ["MMseqs2", "ESM-2", "Smith–Waterman", "HMM (reference-built)"]
    for k, e in enumerate(eng4):
        vals = {}
        for sc, grp in (("S0", "all decoys"), ("S0", "excluding ambiguous decoys"), ("S3", "excluding ambiguous decoys")):
            r = next((x for x in DS if x["engine"] == e and x["scenario"] == sc and x["group"] == grp), None)
            vals[(sc, grp)] = float(r["auroc"]) if r else np.nan
        a_, b_, c_ = vals[("S0", "all decoys")], vals[("S0", "excluding ambiguous decoys")], vals[("S3", "excluding ambiguous decoys")]
        ax.plot([min(a_, b_, c_), max(a_, b_, c_)], [k, k], color="#cbd5e1", lw=2, zorder=1)
        ax.scatter(a_, k, s=24, color=OI["sky"], zorder=3, edgecolor="white", lw=0.5)
        ax.scatter(b_, k, s=24, color=TEAL, zorder=3, edgecolor="white", lw=0.5)
        ax.scatter(c_, k, s=24, color=PURPLE, zorder=3, edgecolor="white", lw=0.5)
    ax.set_yticks(range(len(eng4)))
    ax.set_yticklabels([ps.two_line(e, 12) for e in eng4], fontsize=5.6)
    ax.invert_yaxis()
    ax.set_xlabel("AUROC")
    ax.set_title("Five chitinase decoys and filtering", pad=6, loc="left", fontsize=6.6)
    ax.legend(handles=[Line2D([], [], marker="o", color=OI["sky"], ls="", ms=4, label="S0, all decoys"), Line2D([], [], marker="o", color=TEAL, ls="", ms=4, label="S0, ambiguous decoys out"),
                       Line2D([], [], marker="o", color=PURPLE, ls="", ms=4, label="S3, ambiguous decoys out")], loc="upper center", bbox_to_anchor=(0.5, -0.3), fontsize=5.2, ncol=1)
    ps.grid(ax, "x")

    ax = fig.add_subplot(gs[1, 2])
    ps.panel(ax, "f", -0.12, 1.06)
    eng6 = ["MMseqs2", "Smith–Waterman", "Composition cosine", "HMM (reference-built)", "HMM (Pfam)", "Exact substring"]
    Zs = np.full((len(eng6), len(lens)), np.nan)
    for r in SH:
        if r["engine"] in eng6 and r["length"] in lens:
            Zs[eng6.index(r["engine"]), lens.index(r["length"])] = float(r["auroc_shuffled"])
    im2 = ax.imshow(Zs, cmap="RdBu_r", vmin=0.3, vmax=0.7, aspect="auto")
    for i in range(Zs.shape[0]):
        for j in range(Zs.shape[1]):
            if not np.isnan(Zs[i, j]):
                ax.text(j, i, f"{Zs[i, j]:.2f}".lstrip("0"), ha="center", va="center", fontsize=4.8, color=ps.INK)
    ax.set_xticks(range(len(lens)))
    ax.set_xticklabels(lens, fontsize=5.6)
    ax.set_yticks(range(len(eng6)))
    ax.set_yticklabels([ps.two_line(e, 12) for e in eng6], fontsize=5.4)
    ax.set_xlabel("Peptide length (residues)")
    ax.set_title("Shuffled-residue controls (0.5 = chance)", pad=6, loc="left", fontsize=6.6)
    ax.set_xticks(np.arange(-0.5, len(lens), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(eng6), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.7)
    ax.tick_params(which="both", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im2, ax=ax, fraction=0.045, pad=0.02)
    cb.ax.tick_params(labelsize=5)
    cb.outline.set_visible(False)
    ps.save(fig, FIG, "fig_03_sequence_recognition")


# ---------------------------------------------------------------- Figure 5
def fig5():
    RS = {r["Candidate"]: r for r in rd("rank_stability.csv")}
    RG = {r["Candidate"]: r for r in rd("rank_scenario_range.csv")}
    TA = {r["Candidate"]: r for r in rd("three_axis_prioritisation.csv")}
    GR = rd("rank_scenario_grid.csv")
    top6 = list(RG)[:6]
    fig = plt.figure(figsize=(ps.W2, 5.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1.05, 1.05], hspace=0.55, wspace=0.6, left=0.07, right=0.985, top=0.93, bottom=0.12)
    alphas = ["5", "10", "20", "50"]
    downs = ["0.0", "0.25", "0.5", "0.75"]
    for k, cand in enumerate(("TCSL", "MCL")):
        ax = fig.add_subplot(gs[0, k])
        ps.panel(ax, "ab"[k], -0.3, 1.08)
        Z = np.full((len(alphas), len(downs)), np.nan)
        for r in GR:
            if r["candidate"] == cand and r["p_grade_shift"] == "0.25" and r["alpha"] in alphas and r["p_identity_downgrade"] in downs:
                Z[alphas.index(r["alpha"]), downs.index(r["p_identity_downgrade"])] = float(r["rank1"])
        im = ax.imshow(Z, cmap="YlGnBu", vmin=0, vmax=1, aspect="auto")
        for i in range(Z.shape[0]):
            for j in range(Z.shape[1]):
                ax.text(j, i, f"{Z[i, j] * 100:.0f}", ha="center", va="center", fontsize=5.6, color="white" if Z[i, j] > 0.55 else ps.INK)
        ax.set_xticks(range(len(downs)))
        ax.set_xticklabels(downs, fontsize=5.6)
        ax.set_yticks(range(len(alphas)))
        ax.set_yticklabels(alphas, fontsize=5.6)
        ax.set_xlabel("Probability of identity downgrade", fontsize=5.8)
        ax.set_ylabel("Dirichlet concentration" if k == 0 else "", fontsize=5.8)
        ax.set_title(f"{cand}: chance of ranking first (%)", pad=6, loc="left", fontsize=6.2)
        ax.tick_params(length=0)
        for sp in ax.spines.values():
            sp.set_visible(False)
    cols = [OI["blue"], OI["vermillion"], OI["green"], OI["orange"], OI["purple"], "#6b7280"]
    for k, (lo_k, hi_k, w_k, j_k, ttl) in enumerate((("Rank-1 min", "Rank-1 max", "Rank-1 % (weights)", "Rank-1 % (joint)", "Ranking first"), ("Top-2 min", "Top-2 max", "Top-2 % (weights)", "Top-2 % (joint)", "Ranking in the top two"))):
        ax = fig.add_subplot(gs[1, k])
        ps.panel(ax, "cd"[k], -0.3, 1.08)
        for i, c in enumerate(top6):
            w, j = float(RS[c][w_k]) / 100, float(RS[c][j_k]) / 100
            lo, hi = float(RG[c][lo_k]), float(RG[c][hi_k])
            ax.plot([0, 1], [w, j], "-o", color=cols[i], lw=1.5, ms=4)
            ax.plot([1.4, 1.4], [lo, hi], color=cols[i], lw=3.2, alpha=0.35, solid_capstyle="butt")
            if w > 0.02:
                ax.text(-0.08, w, c.replace("KRL2", "KRL-2"), ha="right", va="center", fontsize=5.4, color=cols[i])
        ax.set_xticks([0, 1, 1.4])
        ax.set_xticklabels(["weights\nvaried", "joint", "48-scen.\nrange"], fontsize=4.8)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(-0.02, 1.02)
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_yticklabels(["0", "25", "50", "75", "100%"], fontsize=5.6)
        ax.set_title(ttl, pad=6, loc="left", fontsize=6.2)
        ps.grid(ax, "y")
    ax = fig.add_subplot(gs[:, 2:])
    ps.panel(ax, "e", -0.1, 1.03)
    tcol = {"L1": TEAL, "L3": ORANGE, "L4": RED}
    ax.axvspan(0, 0.5, ymin=0, ymax=0.5, color="#f8fafc", zorder=0)
    ax.axvspan(0.5, 1.0, ymin=0.5, ymax=1.0, color="#ecfdf5", zorder=0)
    groups = {}
    for c, r in TA.items():
        groups.setdefault((round(float(r["Structural readiness"]) / 0.05), round(float(r["Biological evidence"]) / 0.05)), []).append(c)
    seen_y = {}
    for (gx, gy), cs in sorted(groups.items(), key=lambda kv: (kv[0][1], kv[0][0])):
        side_ = seen_y.get(gy, 0)
        seen_y[gy] = side_ + 1
        for k_, c in enumerate(cs):
            r = TA[c]
            x, yv = float(r["Structural readiness"]) + 0.018 * (k_ - (len(cs) - 1) / 2), float(r["Biological evidence"])
            ax.scatter(x, yv, s=46, color=tcol[r["Legacy tier"]], edgecolor=ps.INK if r["Verification priority"] == "high" else "white", lw=1.4 if r["Verification priority"] == "high" else 0.5, zorder=3, alpha=0.95)
        xm = np.mean([float(TA[c]["Structural readiness"]) for c in cs])
        ym = np.mean([float(TA[c]["Biological evidence"]) for c in cs])
        ax.annotate(", ".join(c.replace("KRL2", "KRL-2") for c in cs), (xm, ym), xytext=(-3, 8 if side_ % 2 == 0 else -13), textcoords="offset points", ha="left", fontsize=5.4, color=ps.INK)
    ax.set_xlim(-0.05, 1.0)
    ax.set_ylim(0.1, 0.78)
    ax.set_xlabel("Structural readiness (0–1)")
    ax.set_ylabel("Biological evidence (0–1)")
    ax.set_title("Structure-ready and evidence-rich is a small corner", pad=7, loc="left", fontsize=6.8)
    ax.legend(handles=[Line2D([], [], marker="o", color=TEAL, ls="", ms=5, label="L1 structural counterpart"), Line2D([], [], marker="o", color=ORANGE, ls="", ms=5, label="L3 unlinked sequence"), Line2D([], [], marker="o", color=RED, ls="", ms=5, label="L4 sequence unresolved"),
                       Line2D([], [], marker="o", mfc="white", mec=ps.INK, color=ps.INK, ls="", ms=5, mew=1.4, label="outline: high verification priority")], loc="lower right", fontsize=5.6)
    ps.grid(ax, "both")
    ps.save(fig, FIG, "fig_05_rank_uncertainty_and_readiness")



def main():
    FIG.mkdir(parents=True, exist_ok=True)
    for f in (fig1, fig2, fig3, fig4, fig5):
        try:
            f()
            print("ok", f.__name__)
        except Exception:
            import traceback

            traceback.print_exc()
            print("FAILED", f.__name__)


if __name__ == "__main__":
    main()
