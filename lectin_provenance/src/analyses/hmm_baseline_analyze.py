"""Profile-HMM baseline (reference-only and Pfam profiles) versus MMseqs2 and ESM-2 on the blinded control and the peptide-length sweep."""
import csv, numpy as np, pandas as pd, matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve
from workflows.lectin_common import ROOT, INK, MUTED, BLUE, ORANGE, TEAL, PURPLE, RED, panel, paths, save_fig, save_table, dump_numbers

S = ROOT / "lectin_provenance/data/sequences"; D = S / "fragment_study"; H = S / "hmm_baseline/scores"; FIG, TAB = paths("lectin_provenance")
def tbl(path):
    best = {}
    for l in open(path):
        if l[0] == "#": continue
        c = l.split(); q, sc = c[0], float(c[5])
        if q not in best or sc > best[q]: best[q] = sc
    return best
def mm_hits(path):
    best = {}
    for l in open(path):
        c = l.rstrip("\n").split("\t")
        if len(c) < 12: continue
        if c[0] not in best or float(c[11]) > best[c[0]]: best[c[0]] = float(c[11])
    return best
ref_meta = {r["seq_id"]: r for r in csv.DictReader(open(S / "blinded_ref_atlas.csv"))}
npz = np.load(S / "esm2_embeddings.npz", allow_pickle=False); idx = {str(s): i for i, s in enumerate(npz["seq_ids"])}
refv = np.vstack([npz["embeddings"][idx[s]] for s in ref_meta if s in idx])
fe = np.load(D / "esm2_fragments.npz", allow_pickle=False); fidx = {str(s): i for i, s in enumerate(fe["seq_ids"])}
M = {"ref": tbl(H / "ref_blinded.tbl"), "pfam": tbl(H / "pfam_blinded.tbl")}; F = {"ref": tbl(H / "ref_fragments.tbl"), "pfam": tbl(H / "pfam_fragments.tbl")}
mmb, mmf = mm_hits(S / "mmseqs_blinded_hits.tsv"), mm_hits(D / "mmseqs_hits.tsv")
# ---- frames
lab = pd.read_csv(S / "blinded_control_labels.csv")
lab["mm"] = lab.query_id.map(lambda q: mmb.get(q, 0.)); lab["esm"] = lab.query_id.map(lambda q: float((refv @ npz["embeddings"][idx[q]]).max()))
lab["hmm_ref"] = lab.query_id.map(lambda q: M["ref"].get(q, 0.)); lab["hmm_pfam"] = lab.query_id.map(lambda q: M["pfam"].get(q, 0.))
lab["block"] = np.where(lab.is_lectin == 1, "P" + lab.cluster_50.fillna(lab.source_accession).astype(str), "D" + lab.source_accession.astype(str))
fl = pd.read_csv(D / "fragment_labels.csv")
fl["mm"] = fl.query_id.map(lambda q: mmf.get(q, 0.)); fl["esm"] = fl.query_id.map(lambda q: float((refv @ fe["embeddings"][fidx[q]]).max()))
fl["hmm_ref"] = fl.query_id.map(lambda q: F["ref"].get(q, 0.)); fl["hmm_pfam"] = fl.query_id.map(lambda q: F["pfam"].get(q, 0.))
fl["block"] = np.where(fl.is_lectin == 1, "P" + fl.cluster_50.fillna(fl.source_accession).astype(str), "D" + fl.source_accession.astype(str))
ENG = ["mm", "esm", "hmm_ref", "hmm_pfam"]; NAME = {"mm": "MMseqs2", "esm": "ESM-2", "hmm_ref": "HMM (reference-built)", "hmm_pfam": "HMM (Pfam)"}
rng = np.random.default_rng(2026)
def tpr_at(y, s, fpr=0.05):
    f, t, _ = roc_curve(y, s); return float(np.interp(fpr, f, t))
def boot(sub, n=2000):
    pb = sorted(sub[sub.is_lectin == 1].block.unique()); nb = sorted(sub[sub.is_lectin == 0].block.unique()); g = {b: np.where(sub.block.values == b)[0] for b in pb + nb}
    y = sub.is_lectin.values; A = {e: [] for e in ENG}
    for _ in range(n):
        sel = np.concatenate([g[x] for x in list(rng.choice(pb, len(pb))) + list(rng.choice(nb, len(nb)))])
        if len(np.unique(y[sel])) < 2: continue
        for e in ENG: A[e].append(roc_auc_score(y[sel], sub[e].values[sel]))
    return A
q = lambda x: (round(float(np.percentile(x, 2.5)), 3), round(float(np.percentile(x, 97.5)), 3))
def summarise(sub, label, key):
    sub = sub.reset_index(drop=True); A = boot(sub); rows = []
    for e in ENG:
        lo, hi = q(A[e]); dl = {}
        for o in ENG:
            if o != e: dl[o] = q(np.array(A[e]) - np.array(A[o]))
        rows.append(dict(group=label, key=key, n=len(sub), engine=NAME[e], auroc=round(roc_auc_score(sub.is_lectin, sub[e]), 3), lo=lo, hi=hi, ap=round(average_precision_score(sub.is_lectin, sub[e]), 3),
                         tpr_at_5pct_fpr=round(tpr_at(sub.is_lectin.values, sub[e].values), 3), no_hit_fraction=round(float((sub[e] == 0).mean()), 3),
                         d_vs_mmseqs=round(roc_auc_score(sub.is_lectin, sub[e]) - roc_auc_score(sub.is_lectin, sub.mm), 3) if e != "mm" else np.nan,
                         d_lo=dl["mm"][0] if e != "mm" else np.nan, d_hi=dl["mm"][1] if e != "mm" else np.nan))
    return rows
rows = []
for md, nm in (("full", "Full-length"), ("truncated_50pct", "Truncated to 50%"), ("short_fragment_35aa", "35-aa fragment")):
    rows += summarise(lab[lab["mode"] == md], nm, md)
rows += summarise(lab, "All 150 blinded queries", "all")
bl = pd.DataFrame(rows)
sw = pd.DataFrame(sum([summarise(sub, f"{L} aa", int(L)) for L, sub in fl.groupby("length")], []))
save_table(bl.rename(columns={"group": "Query set", "n": "Queries", "engine": "Engine", "auroc": "AUROC", "lo": "AUROC lo", "hi": "AUROC hi", "ap": "Average precision", "tpr_at_5pct_fpr": "TPR at 5% FPR", "no_hit_fraction": "No-hit fraction", "d_vs_mmseqs": "AUROC minus MMseqs2", "d_lo": "diff lo", "d_hi": "diff hi"}).drop(columns="key"), TAB, "hmm_baseline_blinded")
save_table(sw.rename(columns={"group": "Fragment length", "n": "Queries", "engine": "Engine", "auroc": "AUROC", "lo": "AUROC lo", "hi": "AUROC hi", "ap": "Average precision", "tpr_at_5pct_fpr": "TPR at 5% FPR", "no_hit_fraction": "No-hit fraction", "d_vs_mmseqs": "AUROC minus MMseqs2", "d_lo": "diff lo", "d_hi": "diff hi"}).drop(columns="key"), TAB, "hmm_baseline_fragment_sweep")
# ---- figure
COL = {"MMseqs2": BLUE, "ESM-2": ORANGE, "HMM (reference-built)": TEAL, "HMM (Pfam)": PURPLE}
fig, ax = plt.subplots(1, 3, figsize=(13.2, 4.0), layout="constrained")
a = ax[0]; lengths = sorted(fl.length.unique()); xs = np.arange(len(lengths))
for nm, c in COL.items():
    s = sw[sw.engine == nm].sort_values("key"); a.plot(xs, s.auroc, marker="o", color=c, lw=1.8, label=nm); a.fill_between(xs, s.lo, s.hi, color=c, alpha=.10)
a.axhline(.5, color=MUTED, ls=":", lw=1); a.set_xticks(xs, [str(x) for x in lengths], fontsize=8); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC (source-blocked 95% band)"); a.legend(fontsize=7.5, loc="upper left", ncol=1); panel(a, "A", "Detection versus peptide length", grid="both")
a = ax[1]; order = ["full", "truncated_50pct", "short_fragment_35aa", "all"]; lbl = ["Full-length", "Truncated\n50%", "35-aa\nfragment", "All 150"]; w = .2
for j, (nm, c) in enumerate(COL.items()):
    s = bl[bl.engine == nm].set_index("key").loc[order]; a.bar(np.arange(4) + (j - 1.5) * w, s.auroc, w, color=c, yerr=[s.auroc - s.lo, s.hi - s.auroc], error_kw=dict(lw=.9, capsize=1.5), label=nm)
a.axhline(.5, color=MUTED, ls=":", lw=1); a.set_xticks(range(4), lbl, fontsize=8); a.set_ylabel("AUROC"); a.set_ylim(.3, 1.02); panel(a, "B", "Blinded control by query type")
a = ax[2]; sub = lab
for e in ENG:
    f, t, _ = roc_curve(sub.is_lectin, sub[e]); a.plot(f, t, color=COL[NAME[e]], lw=1.7, label=f"{NAME[e]}")
a.plot([0, 1], [0, 1], color=MUTED, ls=":", lw=1); a.set_xlabel("False-positive rate (decoys)"); a.set_ylabel("True-positive rate (lectins)"); panel(a, "C", "ROC, all 150 blinded queries", grid="both")
save_fig(fig, FIG, "fig_10_hmm_baseline")
pd.set_option("display.width", 250); print(bl.drop(columns=["key"]).to_string()); print(sw.drop(columns=["key"]).to_string())
dump_numbers({"n_hmm_ref_profiles": 6, "n_hmm_pfam_profiles": 5, "ref_blinded_no_hit": int((lab.hmm_ref == 0).sum()), "pfam_blinded_no_hit": int((lab.hmm_pfam == 0).sum())}, TAB, "hmm_baseline_numbers")
