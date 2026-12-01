"""Peptide-length sweep, reference-leakage audit and paired engine comparison for the blinded sequence control."""
import csv, numpy as np, pandas as pd, matplotlib.pyplot as plt
from collections import defaultdict
from sklearn.metrics import roc_auc_score
from workflows.lectin_common import ROOT, INK, MUTED, BLUE, ORANGE, TEAL, RED, panel, paths, save_fig, save_table, dump_numbers

S = ROOT / "lectin_provenance/data/sequences"; D = S / "fragment_study"; FIG, TAB = paths("lectin_provenance")
ref_meta = {r["seq_id"]: r for r in csv.DictReader(open(S / "blinded_ref_atlas.csv"))}
npz = np.load(S / "esm2_embeddings.npz", allow_pickle=False); idx = {str(s): i for i, s in enumerate(npz["seq_ids"])}
refv = np.vstack([npz["embeddings"][idx[s]] for s in ref_meta if s in idx])
def hits(path):
    best, ident = {}, {}
    for line in open(path):
        c = line.rstrip("\n").split("\t")
        if len(c) < 12: continue
        q, bits, fid = c[0], float(c[11]), float(c[2])
        if q not in best or bits > best[q]: best[q] = bits; ident[q] = fid
    return best, ident
# ---- fragment sweep
fl = pd.read_csv(D / "fragment_labels.csv"); mm, mm_id = hits(D / "mmseqs_hits.tsv")
fe = np.load(D / "esm2_fragments.npz", allow_pickle=False); fidx = {str(s): i for i, s in enumerate(fe["seq_ids"])}
fl["mm"] = fl.query_id.map(lambda q: mm.get(q, 0.0)); fl["esm"] = fl.query_id.map(lambda q: float((refv @ fe["embeddings"][fidx[q]]).max()))
fl["block"] = np.where(fl.is_lectin == 1, "P" + fl.cluster_50.fillna(fl.source_accession).astype(str), "D" + fl.source_accession.astype(str))
rng = np.random.default_rng(2026)
def boot(sub, n=2000):
    pb = sorted(sub[sub.is_lectin == 1].block.unique()); nb = sorted(sub[sub.is_lectin == 0].block.unique()); g = {b: np.where(sub.block.values == b)[0] for b in pb + nb}
    y = sub.is_lectin.values; a, b, d = [], [], []
    for _ in range(n):
        sel = np.concatenate([g[x] for x in list(rng.choice(pb, len(pb))) + list(rng.choice(nb, len(nb)))])
        if len(np.unique(y[sel])) < 2: continue
        u, v = roc_auc_score(y[sel], sub.mm.values[sel]), roc_auc_score(y[sel], sub.esm.values[sel]); a.append(u); b.append(v); d.append(v - u)
    q = lambda x: (round(float(np.percentile(x, 2.5)), 3), round(float(np.percentile(x, 97.5)), 3))
    return q(a), q(b), q(d)
rows = []
for L, sub in fl.groupby("length"):
    sub = sub.reset_index(drop=True); am, ae, dd = boot(sub)
    rows.append(dict(length=L, n=len(sub), mm_auroc=roc_auc_score(sub.is_lectin, sub.mm), mm_lo=am[0], mm_hi=am[1], esm_auroc=roc_auc_score(sub.is_lectin, sub.esm), esm_lo=ae[0], esm_hi=ae[1],
                     diff=roc_auc_score(sub.is_lectin, sub.esm) - roc_auc_score(sub.is_lectin, sub.mm), diff_lo=dd[0], diff_hi=dd[1], frac_mm_nohit=float((sub.mm == 0).mean())))
R = pd.DataFrame(rows).round(3)
out = R.rename(columns={"length": "Fragment length (aa)", "n": "Queries", "mm_auroc": "MMseqs2 AUROC", "mm_lo": "MMseqs2 lo", "mm_hi": "MMseqs2 hi", "esm_auroc": "ESM-2 AUROC", "esm_lo": "ESM-2 lo", "esm_hi": "ESM-2 hi", "diff": "ESM-2 minus MMseqs2", "diff_lo": "diff lo", "diff_hi": "diff hi", "frac_mm_nohit": "MMseqs2 no-hit fraction"})
save_table(out, TAB, "fragment_length_sweep")
# ---- leakage audit on the original queries
lab = pd.read_csv(S / "blinded_control_labels.csv"); bm, bi = hits(S / "mmseqs_blinded_hits.tsv")
lab["ident"] = lab.query_id.map(lambda q: bi.get(q, 0.0)); lab["mm"] = lab.query_id.map(lambda q: bm.get(q, 0.0))
full = lab[lab["mode"] == "full"]
pos = full[full.is_lectin == 1]
leak = dict(n_pos_full=int(len(pos)), max_ident_pos_median=float(pos.ident.median()), pos_ident_ge50=int((pos.ident >= .5).sum()), pos_ident_ge70=int((pos.ident >= .7).sum()),
            pos_no_hit=int((pos.ident == 0).sum()), decoy_ident_median=float(full[full.is_lectin == 0].ident.median()), decoy_ident_ge50=int((full[(full.is_lectin == 0)].ident >= .5).sum()))
bands = full.assign(band=pd.cut(full.ident, [-.01, .01, .3, .4, .5, 1.01], right=False, labels=["no hit", "< 30%", "30–40%", "40–50%", "≥ 50%"])).groupby(["band", "is_lectin"], observed=True).size().unstack(fill_value=0)
save_table(bands.reset_index().rename(columns={0: "Decoys", 1: "Lectins"}), TAB, "blinded_identity_bands")
# ---- figure
fig, ax = plt.subplots(1, 3, figsize=(12.6, 3.9), layout="constrained")
a = ax[0]
for nm, c, lo, hi in (("MMseqs2", BLUE, "mm_lo", "mm_hi"), ("ESM-2 (650M)", ORANGE, "esm_lo", "esm_hi")):
    col = "mm_auroc" if nm.startswith("MM") else "esm_auroc"
    xs = np.arange(len(R)); a.plot(xs, R[col], marker="o", color=c, lw=1.8, label=nm); a.fill_between(xs, R[lo], R[hi], color=c, alpha=.15)
a.axhline(.5, color=MUTED, ls=":", lw=1); a.set_xticks(np.arange(len(R)), R.length.astype(str), fontsize=8); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC (source-blocked 95% band)")
a.legend(fontsize=8, loc="upper left"); panel(a, "A", "Detection versus peptide length", grid="both")
a = ax[1]
a.bar(range(len(R)), R["diff"], color=[TEAL if x > 0 else RED for x in R["diff"]], alpha=.85, yerr=[R["diff"] - R.diff_lo, R.diff_hi - R["diff"]], error_kw=dict(lw=1, capsize=2))
a.axhline(0, color=INK, lw=.8); a.set_xticks(range(len(R)), R.length.astype(str), fontsize=8); a.set_xlabel("Peptide length (aa)"); a.set_ylabel("AUROC: ESM-2 minus MMseqs2"); panel(a, "B", "Paired engine difference")
a = ax[2]
bb = bands.reindex(["no hit", "< 30%", "30–40%", "40–50%", "≥ 50%"]).fillna(0)
a.bar(np.arange(5) - .2, bb.get(1, 0), .4, color=TEAL, label="lectin sources"); a.bar(np.arange(5) + .2, bb.get(0, 0), .4, color=ORANGE, label="decoy sources")
a.set_xticks(range(5), bb.index, fontsize=8); a.set_xlabel("Best identity of full-length query to the reference"); a.set_ylabel("Sources"); a.legend(fontsize=8); panel(a, "C", "Reference leakage audit")
save_fig(fig, FIG, "fig_09_fragment_sweep_and_leakage")
dump_numbers(leak, TAB, "sequence_audit_numbers"); print(out.to_string()); print(leak); print(bands)
