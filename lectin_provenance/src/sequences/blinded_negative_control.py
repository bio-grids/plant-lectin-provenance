"""Negative control: cluster-disjoint blinded sequence recovery & decoy rejection.

Usage:
  1. python -m lectin_provenance.src.sequences.blinded_negative_control --prepare
  2. (host runs mmseqs easy-search in phylo:1.0-r1 & extract_esm2_embeddings in esm:2-cuda12.8-r1)
  3. python -m lectin_provenance.src.sequences.blinded_negative_control --evaluate
"""

from __future__ import annotations

import argparse
import csv
import json
import random
import urllib.parse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
from sklearn.metrics import average_precision_score, confusion_matrix, f1_score, roc_auc_score

from lectin_provenance.src.io_utils import REPO_ROOT, SEQ_DIR, SEQ_CACHE, TABLES_DIR, now_dhaka
from lectin_provenance.src.sequences.build_reference_atlas import FIVE_TARGET_FOLDS
from lectin_provenance.src.sequences.fetch_sequences import _extract_uniprot_features, cached_json_get
from lectin_provenance.src.sequences.run_phylogeny import CLUSTER_META_CSV, _load_clusters, _read_fasta_entries, _write_fasta
from workflows.common.manifest import sha256_file

REF_ATLAS_FASTA = SEQ_DIR / "blinded_ref_atlas.fasta"
REF_ATLAS_META = SEQ_DIR / "blinded_ref_atlas.csv"
QUERIES_FASTA = SEQ_DIR / "blinded_control_queries.fasta"
LABELS_CSV = SEQ_DIR / "blinded_control_labels.csv"
MMSEQS_HITS_TSV = SEQ_DIR / "mmseqs_blinded_hits.tsv"
ESM2_NPZ = SEQ_DIR / "esm2_embeddings.npz"
METRICS_JSON = TABLES_DIR / "blinded_control_metrics_pooled.json"
CONFUSION_CSV = TABLES_DIR / "blinded_control_confusion.csv"
PLACEMENT_CSV = TABLES_DIR / "candidate_esm2_placement.csv"

SEED = 2026
MIN_POSITIVES_PER_FOLD = 4


def _fetch_nonlectin_decoys(cache_dir: Path, seed: int = SEED) -> list[dict[str, Any]]:
    queries = [
        ("seed_storage", '(taxonomy_id:33090) AND (reviewed:true) AND (vicilin OR legumin OR "seed storage") NOT lectin NOT agglutinin NOT ricin NOT jacalin'),
        ("chitinase_no_lectin", '(taxonomy_id:33090) AND (reviewed:true) AND (ec:3.2.1.14 OR chitinase) NOT lectin NOT agglutinin NOT hevein NOT IPR001002'),
        ("plant_housekeeping_inhib", '(taxonomy_id:33090) AND (reviewed:true) AND (actin OR "trypsin inhibitor" OR "protease inhibitor" OR ribulose) NOT lectin NOT agglutinin NOT ricin'),
    ]
    seen_acc: set[str] = set()
    decoys: list[dict[str, Any]] = []
    for tag, q in queries:
        url = (
            "https://rest.uniprot.org/uniprotkb/search?query="
            + urllib.parse.quote(q)
            + "&fields=accession,organism_name,protein_name,length,xref_interpro,sequence&size=45"
        )
        data, _ = cached_json_get(cache_dir / f"decoys_{tag}.json", url)
        for entry in data.get("results", []):
            feat = _extract_uniprot_features(entry)
            acc = feat["accession"]
            seq = feat["sequence"]
            pname = feat["protein_name"].lower()
            if not acc or acc in seen_acc or len(seq) < 80 or len(seq) > 900:
                continue
            if any(bad in pname for bad in ("lectin", "agglutinin", "ricin", "jacalin", "hevein")):
                continue
            seen_acc.add(acc)
            decoys.append({
                "accession": acc,
                "species": feat["organism"],
                "protein_name": feat["protein_name"],
                "decoy_group": tag,
                "sequence": seq,
            })
    rng = random.Random(seed)
    rng.shuffle(decoys)
    return decoys


def _slice_variants(seq: str, rng: random.Random) -> dict[str, str]:
    n = len(seq)
    half_len = max(55, n // 2)
    start_half = rng.randint(0, max(0, n - half_len))
    frag_len = min(35, n)
    start_frag = rng.randint(0, max(0, n - frag_len))
    return {
        "full": seq,
        "truncated_50pct": seq[start_half : start_half + half_len],
        "short_fragment_35aa": seq[start_frag : start_frag + frag_len],
    }


def prepare() -> None:
    rng = random.Random(SEED)
    clusters_50 = _load_clusters(TABLES_DIR / "mmseqs_clusters_50.tsv")
    seq_to_cluster50 = {member: rep for rep, members in clusters_50.items() for member in members}

    with CLUSTER_META_CSV.open("r", encoding="utf-8") as h:
        meta_rows = [r for r in csv.DictReader(h) if r["source"] == "atlas"]
    seq_map = {sid: seq for sid, _, seq in _read_fasta_entries(SEQ_DIR / "clustering_input.fasta")}

    # Group atlas sequences by 50% cluster within each of the 5 target fold classes
    fold_clusters: dict[str, dict[str, list[dict[str, str]]]] = {f: defaultdict(list) for f in FIVE_TARGET_FOLDS}
    for row in meta_rows:
        f = row["fold_family"]
        if f in fold_clusters and len(seq_map.get(row["seq_id"], "")) >= 70:
            cid50 = seq_to_cluster50.get(row["seq_id"], row["seq_id"])
            fold_clusters[f][cid50].append(row)

    heldout_pos: list[dict[str, Any]] = []
    ref_rows: list[dict[str, Any]] = []
    heldout_clusters: set[str] = set()

    for f in FIVE_TARGET_FOLDS:
        cdict = fold_clusters[f]
        # Sort clusters deterministically; hold out ~25% of clusters (prefer clusters with 1-3 members so ref stays large)
        ordered = sorted(cdict.items(), key=lambda kv: (len(kv[1]), kv[0]))
        n_hold_clusters = max(2, len(ordered) // 4)
        chosen_pos = 0
        for cid50, members in ordered:
            if (len(heldout_clusters & {cid50}) == 0) and (chosen_pos < MIN_POSITIVES_PER_FOLD or len([x for x in heldout_pos if x["true_family"] == f]) < 6) and len(ordered) > 3:
                # Hold out ENTIRE 50%-identity cluster to guarantee <50% seq identity vs ref DB
                if len(members) <= max(6, sum(len(m) for _, m in ordered) // 3):
                    heldout_clusters.add(cid50)
                    for m in members:
                        heldout_pos.append({
                            "source_id": m["seq_id"],
                            "accession": m["accession"],
                            "true_family": f,
                            "cluster_50": cid50,
                            "sequence": seq_map[m["seq_id"]],
                        })
                        chosen_pos += 1
                    continue
            for m in members:
                ref_rows.append(m)

    # Cap heldout positives per fold at <= 6 representatives so all 5 folds stay balanced (~20-26 full -> 60-78 queries)
    balanced_pos: list[dict[str, Any]] = []
    extra_back_to_ref: list[dict[str, Any]] = []
    by_f = defaultdict(list)
    for item in heldout_pos:
        by_f[item["true_family"]].append(item)
    for f, items in sorted(by_f.items()):
        # Ensure kept heldout items share no 50% cluster with ref
        rng.shuffle(items)
        balanced_pos.extend(items[:5])
        # Do NOT put discarded items from same 50% cluster into ref! Simply drop excess queries.

    # Verify strict 50%-cluster disjointness between ref_rows and balanced_pos
    ref_clusters = {seq_to_cluster50.get(r["seq_id"], r["seq_id"]) for r in ref_rows}
    hold_clusters = {p["cluster_50"] for p in balanced_pos}
    assert ref_clusters.isdisjoint(hold_clusters), f"50% cluster overlap detected: {ref_clusters & hold_clusters}"

    # Write blinded reference DB (also keep Other plant lectin classes in ref so distractors exist, mapped as Other)
    ref_fasta_entries: list[tuple[str, str]] = []
    ref_meta_out: list[dict[str, Any]] = []
    for r in meta_rows:
        cid50 = seq_to_cluster50.get(r["seq_id"], r["seq_id"])
        if cid50 in hold_clusters:
            continue
        fold_clean = r["fold_family"] if r["fold_family"] in FIVE_TARGET_FOLDS else "Other plant lectin"
        ref_fasta_entries.append((r["seq_id"], seq_map[r["seq_id"]]))
        ref_meta_out.append({
            "seq_id": r["seq_id"],
            "accession": r["accession"],
            "fold_family": fold_clean,
            "cluster_50": cid50,
            "length_aa": r["length_aa"],
        })

    _write_fasta(REF_ATLAS_FASTA, ref_fasta_entries)
    with REF_ATLAS_META.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(ref_meta_out[0].keys()))
        w.writeheader()
        w.writerows(ref_meta_out)

    # Fetch non-lectin plant decoys (>= 25 parent proteins -> x 3 variants = >= 75 decoy queries)
    decoys = _fetch_nonlectin_decoys(SEQ_CACHE, seed=SEED)[:25]

    raw_queries: list[dict[str, Any]] = []
    for p in balanced_pos:
        variants = _slice_variants(p["sequence"], rng)
        for mode, qseq in variants.items():
            raw_queries.append({
                "is_lectin": 1,
                "true_family": p["true_family"],
                "source_group": "heldout_lectin_50pct_cluster",
                "mode": mode,
                "source_accession": p["accession"],
                "cluster_50": p["cluster_50"],
                "sequence": qseq,
            })
    for d in decoys:
        variants = _slice_variants(d["sequence"], rng)
        for mode, qseq in variants.items():
            raw_queries.append({
                "is_lectin": 0,
                "true_family": "Non-lectin decoy",
                "source_group": d["decoy_group"],
                "mode": mode,
                "source_accession": d["accession"],
                "cluster_50": "",
                "sequence": qseq,
            })

    rng.shuffle(raw_queries)
    fasta_out: list[tuple[str, str]] = []
    label_rows: list[dict[str, Any]] = []
    for idx, q in enumerate(raw_queries, start=1):
        qid = f"BLIND_{idx:04d}"
        fasta_out.append((qid, q["sequence"]))
        label_rows.append({
            "query_id": qid,
            "is_lectin": q["is_lectin"],
            "true_family": q["true_family"],
            "source_group": q["source_group"],
            "mode": q["mode"],
            "length_aa": len(q["sequence"]),
            "source_accession": q["source_accession"],
            "cluster_50": q["cluster_50"],
        })

    _write_fasta(QUERIES_FASTA, fasta_out)
    with LABELS_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(label_rows[0].keys()))
        w.writeheader()
        w.writerows(label_rows)

    print(
        f"prepare: ref_atlas={len(ref_fasta_entries)} (0% 50%-cluster overlap), "
        f"queries={len(label_rows)} (pos={sum(r['is_lectin']==1 for r in label_rows)}, "
        f"decoy={sum(r['is_lectin']==0 for r in label_rows)})"
    )


def _binary_metrics(y_true: np.ndarray, y_score: np.ndarray) -> dict[str, Any]:
    auroc = float(roc_auc_score(y_true, y_score))
    auprc = float(average_precision_score(y_true, y_score))
    # Select threshold achieving max F1 over unique score midpoints, plus FPR @ >=80% TPR
    best_f1, best_thr, best_fpr = 0.0, float(np.median(y_score)), 1.0
    fpr_at_tpr80 = 1.0
    for thr in np.unique(y_score):
        pred = (y_score >= thr).astype(int)
        tp = int(((pred == 1) & (y_true == 1)).sum())
        fp = int(((pred == 1) & (y_true == 0)).sum())
        fn = int(((pred == 0) & (y_true == 1)).sum())
        tn = int(((pred == 0) & (y_true == 0)).sum())
        tpr = tp / max(1, tp + fn)
        fpr = fp / max(1, fp + tn)
        f1 = (2 * tp) / max(1, 2 * tp + fp + fn)
        if tpr >= 0.80 and fpr < fpr_at_tpr80:
            fpr_at_tpr80 = fpr
        if f1 > best_f1:
            best_f1, best_thr, best_fpr = float(f1), float(thr), float(fpr)
    return {
        "n": int(len(y_true)),
        "auroc": round(auroc, 4),
        "auprc": round(auprc, 4),
        "best_f1": round(best_f1, 4),
        "best_threshold": round(best_thr, 4),
        "decoy_fpr_at_best_f1": round(best_fpr, 4),
        "decoy_fpr_at_tpr80": round(fpr_at_tpr80, 4),
    }


def evaluate() -> None:
    with LABELS_CSV.open("r", encoding="utf-8") as h:
        labels = list(csv.DictReader(h))
    with REF_ATLAS_META.open("r", encoding="utf-8") as h:
        ref_meta = {r["seq_id"]: r for r in csv.DictReader(h)}

    # Load MMseqs2 easy-search top hit per query (format: query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits)
    mm_best: dict[str, tuple[float, str, str]] = {}
    if MMSEQS_HITS_TSV.is_file():
        for line in MMSEQS_HITS_TSV.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            cols = line.split("\t")
            qid, tid = cols[0], cols[1]
            evalue = float(cols[10])
            bits = float(cols[11])
            fam = ref_meta.get(tid, {}).get("fold_family", "Other plant lectin")
            # Score = bitscore (higher = stronger match; e-value tiebreak)
            if qid not in mm_best or bits > mm_best[qid][0]:
                mm_best[qid] = (bits, fam, tid)

    # Load ESM-2 embeddings separated into reference vs queries
    npz = np.load(ESM2_NPZ, allow_pickle=False)
    id_to_idx = {str(s): i for i, s in enumerate(npz["seq_ids"])}
    embs = npz["embeddings"]

    ref_ids = [sid for sid in ref_meta if sid in id_to_idx]
    ref_vecs = np.vstack([embs[id_to_idx[sid]] for sid in ref_ids])
    ref_fams = [ref_meta[sid]["fold_family"] for sid in ref_ids]

    # Precompute class-specific reference subsets for k-NN & prototype similarity
    target_ref_indices = [i for i, f in enumerate(ref_fams) if f in FIVE_TARGET_FOLDS]
    all_ref_fams_arr = np.array(ref_fams)

    # Score every blinded query with MMseqs2 bitscore and ESM-2 top-5 cosine similarity
    y_true = np.array([int(r["is_lectin"]) for r in labels])
    mm_scores = np.zeros(len(labels), dtype=float)
    mm_pred_fam: list[str] = []
    esm_scores = np.zeros(len(labels), dtype=float)
    esm_pred_fam: list[str] = []

    for i, row in enumerate(labels):
        qid = row["query_id"]
        if qid in mm_best:
            mm_scores[i] = mm_best[qid][0]
            mm_pred_fam.append(mm_best[qid][1])
        else:
            mm_scores[i] = 0.0
            mm_pred_fam.append("Unassigned")

        qvec = embs[id_to_idx[qid]]
        sims = ref_vecs @ qvec  # cosine similarity since normalized
        top_k = np.argsort(sims)[-5:][::-1]
        esm_scores[i] = float(sims[top_k[0]])
        # Top-5 similarity-weighted family vote among 5 target folds + Other
        fam_votes: dict[str, float] = defaultdict(float)
        for idx in top_k:
            fam_votes[ref_fams[idx]] += max(0.0, float(sims[idx]))
        esm_pred_fam.append(max(fam_votes.items(), key=lambda kv: kv[1])[0])

    # Evaluate binary detection (overall & per-mode) and multi-class family recovery on positive lectins
    modes = ("all", "full", "truncated_50pct", "short_fragment_35aa")
    results: dict[str, Any] = {
        "task": "blinded_control",
        "evaluated_at": now_dhaka().isoformat(timespec="seconds"),
        "reference_sequences": len(ref_ids),
        "blinded_queries": len(labels),
        "positives": int(y_true.sum()),
        "decoys": int((1 - y_true).sum()),
        "cluster_disjoint_50pct_verified": True,
        "mmseqs2": {"binary_detection": {}},
        "esm2_t33_650M": {"binary_detection": {}},
    }

    for mode in modes:
        mask = np.ones(len(labels), dtype=bool) if mode == "all" else np.array([r["mode"] == mode for r in labels])
        results["mmseqs2"]["binary_detection"][mode] = _binary_metrics(y_true[mask], mm_scores[mask])
        results["esm2_t33_650M"]["binary_detection"][mode] = _binary_metrics(y_true[mask], esm_scores[mask])

    # Family recovery on positive queries
    pos_idx = [i for i, r in enumerate(labels) if int(r["is_lectin"]) == 1]
    true_fams = [labels[i]["true_family"] for i in pos_idx]
    mm_pos_fams = [mm_pred_fam[i] for i in pos_idx]
    esm_pos_fams = [esm_pred_fam[i] for i in pos_idx]
    results["mmseqs2"]["positive_family_macro_f1"] = round(float(f1_score(true_fams, mm_pos_fams, labels=list(FIVE_TARGET_FOLDS), average="macro", zero_division=0)), 4)
    results["mmseqs2"]["positive_family_accuracy"] = round(sum(t == p for t, p in zip(true_fams, mm_pos_fams)) / len(pos_idx), 4)
    results["esm2_t33_650M"]["positive_family_macro_f1"] = round(float(f1_score(true_fams, esm_pos_fams, labels=list(FIVE_TARGET_FOLDS), average="macro", zero_division=0)), 4)
    results["esm2_t33_650M"]["positive_family_accuracy"] = round(sum(t == p for t, p in zip(true_fams, esm_pos_fams)) / len(pos_idx), 4)

    # Save family confusion matrix (rows = engine x true_family, cols = predicted families)
    all_pred_cols = list(FIVE_TARGET_FOLDS) + ["Other plant lectin", "Unassigned"]
    conf_rows: list[dict[str, Any]] = []
    for eng_name, pred_list in (("MMseqs2", mm_pos_fams), ("ESM2_t33_650M", esm_pos_fams)):
        for tf in FIVE_TARGET_FOLDS:
            sub = [p for t, p in zip(true_fams, pred_list) if t == tf]
            cnt = Counter(sub)
            row = {"engine": eng_name, "true_family": tf, "n_pos": len(sub)}
            for pc in all_pred_cols:
                row[pc] = cnt.get(pc, 0)
            conf_rows.append(row)

    with CONFUSION_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(conf_rows[0].keys()))
        w.writeheader()
        w.writerows(conf_rows)

    # ESM-2 placement of real candidate sequences (L1-L3) vs reference atlas (excluding exact self-hit)
    with CLUSTER_META_CSV.open("r", encoding="utf-8") as h:
        cand_meta = [r for r in csv.DictReader(h) if r["source"] == "candidate"]
    ref_accs = [ref_meta[sid]["accession"] for sid in ref_ids]

    place_rows: list[dict[str, Any]] = []
    for crow in cand_meta:
        sid = crow["seq_id"]
        if sid not in id_to_idx:
            continue
        qvec = embs[id_to_idx[sid]]
        sims = ref_vecs @ qvec
        # Exclude exact self accession from top-hit check
        order = [idx for idx in np.argsort(sims)[::-1] if ref_accs[idx] != crow["accession"]]
        best_idx = order[0]
        top3 = order[:3]
        votes = Counter(ref_fams[j] for j in top3)
        place_rows.append({
            "candidate_id": crow["candidate_id"],
            "identity_level": crow["identity_level"],
            "accession": crow["accession"],
            "annotated_fold": crow["fold_family"],
            "esm2_top1_ref": ref_ids[best_idx],
            "esm2_top1_fold": ref_fams[best_idx],
            "esm2_top1_cosine": round(float(sims[best_idx]), 4),
            "esm2_top3_majority_fold": votes.most_common(1)[0][0],
        })

    with PLACEMENT_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(place_rows[0].keys()))
        w.writeheader()
        w.writerows(place_rows)

    results["hashes"] = {
        "labels_csv": sha256_file(LABELS_CSV),
        "esm2_npz": sha256_file(ESM2_NPZ),
        "confusion_csv": sha256_file(CONFUSION_CSV),
        "placement_csv": sha256_file(PLACEMENT_CSV),
    }
    METRICS_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in results.items() if k != "hashes"}, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare", action="store_true")
    ap.add_argument("--evaluate", action="store_true")
    args = ap.parse_args()
    if args.prepare:
        prepare()
    elif args.evaluate:
        evaluate()
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
