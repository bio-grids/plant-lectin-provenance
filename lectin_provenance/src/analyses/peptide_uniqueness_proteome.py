"""Tryptic peptide uniqueness with sequence and mass collisions against species proteomes (supersedes the estimate against the 745-entry collection alone).

For every candidate and reference lectin: tryptic peptides (cleavage after K or R, not before P; up to one missed cleavage; 6-30 residues; I and L equivalent; monoisotopic [M] masses with fixed
cysteine carbamidomethylation) and, against (a) the 745-entry plant lectin collection and (b) a UniProt reference proteome of the same species or the closest available relative:
  * sequence-unique  : no other protein in the background yields the same peptide (relevant to LC-MS/MS identification)
  * mass-unique      : no peptide of a different sequence within +-10 ppm (relevant to peptide mass fingerprinting)
  * both             : sequence- and mass-unique against both backgrounds
A background protein that shares >= 95% of the candidate's peptides is treated as the same protein (isoform or duplicate entry) and excluded. Post-translational modification, processing,
glycosylation and missed-cleavage patterns beyond one are not modelled. Backgrounds are proteomes of the same species, a congener, a relative or, where none exists, a distant plant (flagged).
Usage (repo root, md-analysis image): python -m lectin_provenance.src.analyses.peptide_uniqueness_proteome
"""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
from Bio import SeqIO

from workflows.lectin_common import ROOT, dump_numbers, paths, save_table

STUDY = ROOT / "lectin_provenance"; PROT = ROOT / "lectin_provenance/data/downloads/proteomes"; FIG, TAB = paths("lectin_provenance")
MONO = dict(G=57.02146, A=71.03711, S=87.03203, P=97.05276, V=99.06841, T=101.04768, C=160.03065, L=113.08406, I=113.08406, N=114.04293, D=115.02694, Q=128.05858, K=128.09496, E=129.04259,
            M=131.04049, H=137.05891, F=147.06841, R=156.10111, Y=163.06333, W=186.07931); WATER = 18.010565
AA = "ACDEFGHIKLMNPQRSTVWY"; TABLE = np.zeros(128); [TABLE.__setitem__(ord(a), MONO[a]) for a in AA]
PPM = 10e-6
# candidate -> (proteome file stem, relation to the candidate species)
BG = {"DLLII": ("Vigna_unguiculata_UP000501690", "same tribe (Phaseoleae)"), "FRIL": ("Vigna_unguiculata_UP000501690", "same tribe (Phaseoleae)"), "TCSL": ("Cucumis_sativus_UP000029981", "same family (Cucurbitaceae)"),
      "MCL": ("Momordica_charantia_UP000504603", "same species"), "CPL": ("Cucurbita_moschata_UP000504609", "same genus"), "MOSL": ("Arabidopsis_thaliana_UP000006548", "distant (Brassicales)"),
      "AML": ("Colocasia_esculenta_UP000652761", "same family (Araceae)"), "PgL": ("Punica_granatum_UP000515151", "same species"), "STL": ("Solanum_tuberosum_UP000011115", "same species"),
      "AGL": ("Beta_vulgaris_UP000035740", "distant (Caryophyllales)"), "PEA": ("Pisum_sativum_UP001058974", "same species"), "PNA": ("Arachis_hypogaea_UP001662300", "same species"),
      "SBA": ("Glycine_max_UP000008827", "same species"), "LCA": ("Pisum_sativum_UP001058974", "same tribe (Fabeae)")}


def digest(seq):
    """Return (starts, ends, masses) of tryptic peptides, <= 1 missed cleavage, 6-30 aa; vectorised."""
    n = len(seq); cut = [0] + [i + 1 for i in range(n - 1) if seq[i] in "KR" and seq[i + 1] != "P"] + [n]
    cs = np.cumsum(np.concatenate([[0.0], TABLE[np.frombuffer(seq.encode(), np.uint8)]]))
    s, e = [], []
    for k in range(len(cut) - 1):
        for m in (1, 2):
            if k + m < len(cut):
                s.append(cut[k]); e.append(cut[k + m])
    s = np.array(s); e = np.array(e); ln = e - s; ok = (ln >= 6) & (ln <= 30)
    return s[ok], e[ok], cs[e[ok]] - cs[s[ok]] + WATER


def norm(x):
    return x.replace("I", "L")


def fasta(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as f:
        yield from SeqIO.parse(f, "fasta")


cands = {r.id.split("|")[0]: str(r.seq).upper() for r in SeqIO.parse(STUDY / "data/sequences/candidate_lectins.fasta", "fasta")}
atlas = [(r.id, str(r.seq).upper()) for r in SeqIO.parse(STUDY / "data/sequences/unilectin3d_plant_atlas.fasta", "fasta")]
cpep = {}
for c, sq in cands.items():
    s, e, m = digest(sq); cpep[c] = pd.DataFrame(dict(start=s + 1, end=e, peptide=[norm(sq[a:b]) for a, b in zip(s, e)], raw=[sq[a:b] for a, b in zip(s, e)], mass=m)).drop_duplicates("peptide").reset_index(drop=True)


def scan(background, name=""):
    """Collect, for every background protein and candidate, which candidate peptides it reproduces (same sequence) or mass-matches (different sequence within tolerance)."""
    hits = {c: [] for c in cpep}; nprot = 0
    allm = np.concatenate([cpep[c].mass.values for c in cpep]); owner = np.concatenate([[c] * len(cpep[c]) for c in cpep]); pos = np.concatenate([np.arange(len(cpep[c])) for c in cpep])
    order = np.argsort(allm); allm = allm[order]; owner = owner[order]; pos = pos[order]
    for pid, sq in background:
        nprot += 1
        if len(sq) < 6:
            continue
        s, e, m = digest(sq)
        if len(m) == 0:
            continue
        lo = np.searchsorted(allm, m * (1 - PPM), "left"); hi = np.searchsorted(allm, m * (1 + PPM), "right"); hit = np.where(hi > lo)[0]
        if len(hit) == 0:
            continue
        by = {}
        for k in hit:
            pep = norm(sq[s[k]:e[k]])
            for j in range(lo[k], hi[k]):
                by.setdefault(owner[j], []).append((pos[j], pep))
        for c, lst in by.items():
            sp = {p_ for p_, pep in lst if pep == cpep[c].peptide.iloc[p_]}; mp = {p_ for p_, pep in lst if pep != cpep[c].peptide.iloc[p_]}
            hits[c].append((pid, sp, mp))
    return dict(hits=hits, proteins=nprot)


def finalize(scanned, c, same_species):
    """Apply the same-protein rules and return per-peptide sequence/mass collision counts, the number of excluded entries and the best competitor by matched peptide masses.
    Same species: an entry sharing >= 95% of the candidate's peptides is the same protein. Other species: the single best-sharing entry (>= 50% shared) is taken as the ortholog and excluded
    (the candidate species itself is not in the background), further paralogues compete."""
    n = len(cpep[c]); h = scanned["hits"][c]; excl = set()
    if same_species:
        excl = {pid for pid, sp, mp in h if len(sp) >= 0.95 * n}
    elif h:
        best = max(h, key=lambda t: len(t[1]))
        if len(best[1]) >= 0.5 * n:
            excl = {best[0]}
    seq = np.zeros(n, int); mass = np.zeros(n, int); top = (0, "")
    for pid, sp, mp in h:
        if pid in excl:
            continue
        for p_ in sp:
            seq[p_] += 1
        for p_ in mp:
            mass[p_] += 1
        matched = len(sp | mp)
        if matched > top[0]:
            top = (matched, pid.split("|")[1] if "|" in pid else pid)
    return dict(seq=seq, mass=mass, self=len(excl), proteins=scanned["proteins"], top=top)


R_atlas = scan([(i, sq) for i, sq in atlas])
SCAN = {}
for stem in sorted({v[0] for v in BG.values()}):
    SCAN[stem] = scan((r.id, str(r.seq).upper()) for r in fasta(next(PROT.glob(f"{stem}.fasta.gz")))); print("scanned", stem, SCAN[stem]["proteins"], flush=True)

rows, pl = [], []
for c, (stem, rel) in BG.items():
    df = cpep[c].copy(); a = finalize(R_atlas, c, True); p = finalize(SCAN[stem], c, rel == "same species")
    df["seq_unique_atlas"] = a["seq"] == 0; df["mass_unique_atlas"] = a["mass"] == 0; df["seq_unique_proteome"] = p["seq"] == 0; df["mass_unique_proteome"] = p["mass"] == 0
    df["unique_both"] = df.seq_unique_atlas & df.seq_unique_proteome & df.mass_unique_atlas & df.mass_unique_proteome
    df["seq_unique_both"] = df.seq_unique_atlas & df.seq_unique_proteome
    cov = lambda mask: round(100 * len(set().union(*[set(range(r.start, r.end + 1)) for r in df[mask].itertuples()])) / len(cands[c]), 1) if mask.any() else 0.0
    rows.append(dict(Candidate=c, Background=stem.rsplit("_", 1)[0].replace("_", " "), Relation=rel, **{"Background proteins": p["proteins"], "Same-protein or ortholog entries excluded": p["self"]}, **{"Length (aa)": len(cands[c]), "Tryptic peptides": len(df),
                     "Sequence-unique, atlas (%)": round(100 * df.seq_unique_atlas.mean(), 1), "Sequence-unique, proteome (%)": round(100 * df.seq_unique_proteome.mean(), 1), "Mass-unique ±10 ppm, proteome (%)": round(100 * df.mass_unique_proteome.mean(), 1),
                     "Sequence-unique, both (peptides)": int(df.seq_unique_both.sum()), "Sequence- and mass-unique, both (peptides)": int(df.unique_both.sum()),
                     "Coverage by sequence-unique peptides (%)": cov(df.seq_unique_both), "Best competitor: peptide masses matched (of candidate peptides)": f"{p['top'][0]} of {len(df)}", "Best competitor": p["top"][1], "Coverage by sequence- and mass-unique peptides (%)": cov(df.unique_both)}))
    df.insert(0, "Candidate", c); pl.append(df[["Candidate", "start", "end", "raw", "mass", "seq_unique_atlas", "seq_unique_proteome", "mass_unique_atlas", "mass_unique_proteome", "unique_both"]])
T = pd.DataFrame(rows); save_table(T, TAB, "peptide_uniqueness_proteome")
PL = pd.concat(pl); PL["mass"] = PL.mass.round(4); PL.columns = ["Candidate", "Start", "End", "Peptide", "Monoisotopic mass (Da, Cys carbamidomethyl)", "Sequence-unique, atlas", "Sequence-unique, proteome", "Mass-unique, atlas", "Mass-unique, proteome", "Unique against both backgrounds"]
save_table(PL, TAB, "peptide_list_candidates")
dump_numbers(dict(table=T.to_dict("records")), TAB, "peptide_uniqueness_proteome_numbers")
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); print(T.to_string())
