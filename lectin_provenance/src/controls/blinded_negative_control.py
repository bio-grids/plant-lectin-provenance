"""Source-accession & 50%-cluster blocked bootstrap 95% CIs for blinded sequence control.

Usage: python -m lectin_provenance.src.controls.blinded_negative_control
"""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from typing import Any

import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

from lectin_provenance.src.io_utils import TABLES_DIR, now_dhaka
from lectin_provenance.src.sequences.blinded_negative_control import (
    ESM2_NPZ,
    LABELS_CSV,
    MMSEQS_HITS_TSV,
    REF_ATLAS_META,
    _binary_metrics,
)
from workflows.common.manifest import sha256_file

BOOTSTRAP_METRICS_JSON = TABLES_DIR / "blinded_control_metrics_source_bootstrap.json"
BOOTSTRAP_INTERVALS_CSV = TABLES_DIR / "blinded_control_bootstrap_ci.csv"


def _blocked_bootstrap_ci(
    y_true: np.ndarray,
    y_score: np.ndarray,
    block_ids: list[str],
    n_boot: int = 2000,
    seed: int = 2026,
) -> dict[str, tuple[float, float]]:
    rng = np.random.default_rng(seed)
    pos_blocks = sorted({b for b, yt in zip(block_ids, y_true) if yt == 1})
    neg_blocks = sorted({b for b, yt in zip(block_ids, y_true) if yt == 0})
    idx_by_block: dict[str, list[int]] = defaultdict(list)
    for i, b in enumerate(block_ids):
        idx_by_block[b].append(i)

    aurocs, auprcs, fprs80 = [], [], []
    for _ in range(n_boot):
        pb = rng.choice(pos_blocks, size=len(pos_blocks), replace=True)
        nb = rng.choice(neg_blocks, size=len(neg_blocks), replace=True)
        sel = [i for b in list(pb) + list(nb) for i in idx_by_block[b]]
        yt = y_true[sel]
        ys = y_score[sel]
        if len(np.unique(yt)) < 2:
            continue
        aurocs.append(float(roc_auc_score(yt, ys)))
        auprcs.append(float(average_precision_score(yt, ys)))
        m = _binary_metrics(yt, ys)
        fprs80.append(m["decoy_fpr_at_tpr80"])

    def _ci(vals: list[float]) -> tuple[float, float]:
        return (round(float(np.percentile(vals, 2.5)), 4), round(float(np.percentile(vals, 97.5)), 4))

    return {"auroc_ci95": _ci(aurocs), "auprc_ci95": _ci(auprcs), "fpr_at_tpr80_ci95": _ci(fprs80)}


def main() -> None:
    with LABELS_CSV.open("r", encoding="utf-8") as h:
        labels = list(csv.DictReader(h))
    with REF_ATLAS_META.open("r", encoding="utf-8") as h:
        ref_meta = {r["seq_id"]: r for r in csv.DictReader(h)}

    mm_best: dict[str, float] = {}
    if MMSEQS_HITS_TSV.is_file():
        for line in MMSEQS_HITS_TSV.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            cols = line.split("\t")
            qid, bits = cols[0], float(cols[11])
            if qid not in mm_best or bits > mm_best[qid]:
                mm_best[qid] = bits

    npz = np.load(ESM2_NPZ, allow_pickle=False)
    id_to_idx = {str(s): i for i, s in enumerate(npz["seq_ids"])}
    embs = npz["embeddings"]
    ref_ids = [sid for sid in ref_meta if sid in id_to_idx]
    ref_vecs = np.vstack([embs[id_to_idx[sid]] for sid in ref_ids])

    y_true = np.array([int(r["is_lectin"]) for r in labels])
    mm_scores = np.array([mm_best.get(r["query_id"], 0.0) for r in labels], dtype=float)
    esm_scores = np.array([float((ref_vecs @ embs[id_to_idx[r["query_id"]]]).max()) for r in labels], dtype=float)
    # Block by cluster_50 for positives and source_accession for decoys
    blocks = [
        f"POS_{r['cluster_50'] or r['source_accession']}" if int(r["is_lectin"]) == 1 else f"DEC_{r['source_accession']}"
        for r in labels
    ]

    pos_accessions = len({r["source_accession"] for r in labels if int(r["is_lectin"]) == 1})
    pos_clusters = len({r["cluster_50"] for r in labels if int(r["is_lectin"]) == 1})
    decoy_accessions = len({r["source_accession"] for r in labels if int(r["is_lectin"]) == 0})

    ci_rows: list[dict[str, Any]] = []
    out: dict[str, Any] = {
        "task": "blinded_control",
        "evaluated_at": now_dhaka().isoformat(timespec="seconds"),
        "unique_positive_accessions": pos_accessions,
        "unique_positive_50pct_clusters": pos_clusters,
        "unique_decoy_accessions": decoy_accessions,
        "total_queries": len(labels),
        "bootstrap_draws": 2000,
        "engines": {},
    }

    for eng_name, scores in (("mmseqs2", mm_scores), ("esm2_t33_650M", esm_scores)):
        out["engines"][eng_name] = {}
        for mode in ("all", "full", "truncated_50pct", "short_fragment_35aa"):
            mask = np.ones(len(labels), dtype=bool) if mode == "all" else np.array([r["mode"] == mode for r in labels])
            m = _binary_metrics(y_true[mask], scores[mask])
            sub_blocks = [b for b, flag in zip(blocks, mask) if flag]
            cis = _blocked_bootstrap_ci(y_true[mask], scores[mask], sub_blocks)
            out["engines"][eng_name][mode] = {**m, **cis}
            ci_rows.append({
                "engine": eng_name,
                "mode": mode,
                "n_queries": m["n"],
                "auroc": m["auroc"],
                "auroc_ci95_lo": cis["auroc_ci95"][0],
                "auroc_ci95_hi": cis["auroc_ci95"][1],
                "auprc": m["auprc"],
                "auprc_ci95_lo": cis["auprc_ci95"][0],
                "auprc_ci95_hi": cis["auprc_ci95"][1],
                "decoy_fpr_at_tpr80": m["decoy_fpr_at_tpr80"],
                "fpr80_ci95_lo": cis["fpr_at_tpr80_ci95"][0],
                "fpr80_ci95_hi": cis["fpr_at_tpr80_ci95"][1],
            })

    with BOOTSTRAP_INTERVALS_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(ci_rows[0].keys()))
        w.writeheader()
        w.writerows(ci_rows)

    out["hashes"] = {"bootstrap_ci_csv": sha256_file(BOOTSTRAP_INTERVALS_CSV)}
    BOOTSTRAP_METRICS_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"{pos_accessions} pos acc ({pos_clusters} clusters) + {decoy_accessions} decoy acc -> {BOOTSTRAP_INTERVALS_CSV}")


if __name__ == "__main__":
    main()
