"""Prepare MMseqs2/MAFFT/IQ-TREE2 inputs and summarize clustering and phylogeny outputs.

Tool execution runs inside ``firesimulations/phylo:1.0-r1`` (no Docker-in-Docker required):
  1. ``python -m lectin_provenance.src.sequences.run_phylogeny --prepare-cluster``
  2. (host runs ``mmseqs easy-cluster`` at 0.90, 0.70, 0.50 in ``firesimulations/phylo:1.0-r1``)
  3. ``python -m lectin_provenance.src.sequences.run_phylogeny --prepare-trees``
  4. (host runs ``mafft --auto`` & ``iqtree2 -m MFP -B 1000 -T AUTO --seed 2026`` in ``firesimulations/phylo:1.0-r1``)
  5. ``python -m lectin_provenance.src.sequences.run_phylogeny --summarize``
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from lectin_provenance.src.io_utils import ALIGN_DIR, PHYLO_DIR, REPO_ROOT, SEQ_DIR, TABLES_DIR
from lectin_provenance.src.sequences.assign_identity import IDENTITY_CSV
from lectin_provenance.src.sequences.build_reference_atlas import ATLAS_CSV, ATLAS_FASTA
from lectin_provenance.src.sequences.fetch_sequences import CANDIDATE_FASTA
from workflows.common.manifest import sha256_file

CLUSTER_INPUT_FASTA = SEQ_DIR / "clustering_input.fasta"
CLUSTER_META_CSV = TABLES_DIR / "clustering_input_metadata.csv"
MMSEQS_SUMMARY_CSV = TABLES_DIR / "mmseqs_clustering_summary.csv"
PHYLO_SUMMARY_CSV = TABLES_DIR / "phylogeny_summary.csv"
FAMILY_MANIFEST_JSON = SEQ_DIR / "phylogeny_families.json"

THRESHOLDS = ("90", "70", "50")


def _read_fasta_entries(path: Path) -> list[tuple[str, str, str]]:
    entries: list[tuple[str, str, str]] = []
    hdr, seq = "", []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr:
                seq_id = hdr.split()[0]
                entries.append((seq_id, hdr, "".join(seq)))
            hdr = line[1:]
            seq = []
        else:
            seq.append(line)
    if hdr:
        seq_id = hdr.split()[0]
        entries.append((seq_id, hdr, "".join(seq)))
    return entries


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as handle:
        for seq_id, seq in records:
            handle.write(f">{seq_id}\n")
            for i in range(0, len(seq), 70):
                handle.write(seq[i : i + 70] + "\n")


def _normalize_family_slug(fold: str) -> str:
    low = fold.lower()
    if "legume" in low or "l-type" in low:
        return "legume_l_type"
    if "jacalin" in low:
        return "jacalin_related"
    if "monocot" in low or "gna" in low:
        return "monocot_gna_like"
    if "ricin" in low:
        return "ricin_b"
    if "hevein" in low or "chitin" in low:
        return "hevein_chitin"
    if "nect" in low or "nictaba" in low or "phloem" in low:
        return "nictaba_phloem"
    return "other_plant_lectin"


def prepare_cluster() -> None:
    """Combine deduplicated atlas + L1-L3 candidates with clean IDs for MMseqs2 clustering."""
    ALIGN_DIR.mkdir(parents=True, exist_ok=True)
    PHYLO_DIR.mkdir(parents=True, exist_ok=True)

    with ATLAS_CSV.open("r", encoding="utf-8") as h:
        atlas_meta = {r["uniprot_accession"]: r for r in csv.DictReader(h)}
    with IDENTITY_CSV.open("r", encoding="utf-8") as h:
        ident_meta = {r["candidate_id"]: r for r in csv.DictReader(h)}

    combined: list[tuple[str, str]] = []
    meta_rows: list[dict[str, Any]] = []
    seen_ids: set[str] = set()

    # Add reference atlas sequences
    for full_id, _, seq in _read_fasta_entries(ATLAS_FASTA):
        acc = full_id.split("|")[0]
        rec = atlas_meta[acc]
        short_id = f"ATLAS_{acc}"
        if short_id in seen_ids:
            continue
        seen_ids.add(short_id)
        combined.append((short_id, seq))
        meta_rows.append({
            "seq_id": short_id,
            "source": "atlas",
            "candidate_id": "",
            "accession": acc,
            "identity_level": "reference",
            "fold_family": rec["fold_family"],
            "family_slug": _normalize_family_slug(rec["fold_family"]),
            "length_aa": len(seq),
        })

    # Add L1, L2, and explicitly tagged L3 species-level candidate sequences
    for full_id, _, seq in _read_fasta_entries(CANDIDATE_FASTA):
        parts = full_id.split("|")
        cid, acc = parts[0], parts[1]
        id_row = ident_meta[cid]
        lvl = id_row["identity_level"]
        if lvl not in {"L1", "L2", "L3"}:
            continue
        short_id = f"CAND_{cid}_{lvl}_{acc}"
        if short_id in seen_ids:
            continue
        seen_ids.add(short_id)
        combined.append((short_id, seq))
        meta_rows.append({
            "seq_id": short_id,
            "source": "candidate",
            "candidate_id": cid,
            "accession": acc,
            "identity_level": lvl,
            "fold_family": id_row["fold_class"],
            "family_slug": _normalize_family_slug(id_row["fold_class"]),
            "length_aa": len(seq),
        })

    _write_fasta(CLUSTER_INPUT_FASTA, combined)
    with CLUSTER_META_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(meta_rows[0].keys()))
        w.writeheader()
        w.writerows(meta_rows)
    print(f"prepare-cluster: {len(combined)} sequences -> {CLUSTER_INPUT_FASTA}")


def _load_clusters(tsv_path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = defaultdict(list)
    for line in tsv_path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        rep, member = line.split("\t")[:2]
        clusters[rep].append(member)
    return dict(clusters)


def prepare_trees(max_taxa_per_family: int = 45) -> None:
    """Build representative per-family FASTAs for MAFFT + IQ-TREE2 using 70% cluster reps."""
    clusters_70 = _load_clusters(TABLES_DIR / "mmseqs_clusters_70.tsv")
    with CLUSTER_META_CSV.open("r", encoding="utf-8") as h:
        meta = {r["seq_id"]: r for r in csv.DictReader(h)}
    seq_map = {sid: seq for sid, _, seq in _read_fasta_entries(CLUSTER_INPUT_FASTA)}

    # Identify families with at least 1 target sequence (L1, L2, or tagged L3) and >= 4 taxa total
    cand_families = sorted({r["family_slug"] for r in meta.values() if r["source"] == "candidate"})
    rep_set = set(clusters_70.keys())

    built: list[dict[str, Any]] = []
    for fam in cand_families:
        cand_ids = sorted(sid for sid, r in meta.items() if r["family_slug"] == fam and r["source"] == "candidate")
        # Collect 70% cluster reps in this family; if too few reps, include additional atlas members deterministically
        fam_atlas_reps = sorted(
            sid for sid, r in meta.items()
            if r["family_slug"] == fam and r["source"] == "atlas" and sid in rep_set
        )
        fam_atlas_other = sorted(
            sid for sid, r in meta.items()
            if r["family_slug"] == fam and r["source"] == "atlas" and sid not in rep_set
        )
        selected_atlas = (fam_atlas_reps + fam_atlas_other)[: max(4, max_taxa_per_family - len(cand_ids))]
        taxa_ids = cand_ids + selected_atlas
        if len(taxa_ids) < 4:
            continue
        in_fasta = ALIGN_DIR / f"{fam}_input.fasta"
        _write_fasta(in_fasta, [(sid, seq_map[sid]) for sid in taxa_ids])
        built.append({
            "family_slug": fam,
            "n_taxa": len(taxa_ids),
            "n_candidates": len(cand_ids),
            "candidate_ids": cand_ids,
            "input_fasta": in_fasta.relative_to(REPO_ROOT).as_posix(),
            "mafft_fasta": (ALIGN_DIR / f"{fam}_mafft.fasta").relative_to(REPO_ROOT).as_posix(),
            "iqtree_prefix": (PHYLO_DIR / fam).relative_to(REPO_ROOT).as_posix(),
        })

    FAMILY_MANIFEST_JSON.write_text(json.dumps({"families": built}, indent=2) + "\n", encoding="utf-8")
    print(f"prepare-trees: {len(built)} family alignment inputs -> {FAMILY_MANIFEST_JSON}")


def summarize() -> None:
    """Summarize monotonic MMseqs2 cluster statistics and IQ-TREE2 phylogenies."""
    with CLUSTER_META_CSV.open("r", encoding="utf-8") as h:
        meta = {r["seq_id"]: r for r in csv.DictReader(h)}

    summary_rows: list[dict[str, Any]] = []
    prev_clusters: int | None = None
    for pct in THRESHOLDS:
        tsv = TABLES_DIR / f"mmseqs_clusters_{pct}.tsv"
        clusters = _load_clusters(tsv)
        n_clust = len(clusters)
        n_members = sum(len(v) for v in clusters.values())
        cand_clusters = {
            rep for rep, members in clusters.items()
            if any(m.startswith("CAND_") for m in members)
        }
        singletons = sum(1 for v in clusters.values() if len(v) == 1)
        if prev_clusters is not None and n_clust > prev_clusters:
            raise AssertionError(f"Non-monotonic clustering at {pct}%: {n_clust} > {prev_clusters}")
        prev_clusters = n_clust
        summary_rows.append({
            "identity_threshold_pct": int(pct),
            "total_sequences": n_members,
            "total_clusters": n_clust,
            "singleton_clusters": singletons,
            "clusters_with_candidates": len(cand_clusters),
            "largest_cluster_size": max(len(v) for v in clusters.values()),
            "tsv_sha256": sha256_file(tsv),
        })

    with MMSEQS_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)

    fam_manifest = json.loads(FAMILY_MANIFEST_JSON.read_text(encoding="utf-8"))["families"]
    phylo_rows: list[dict[str, Any]] = []
    for item in fam_manifest:
        fam = item["family_slug"]
        mafft_path = REPO_ROOT / item["mafft_fasta"]
        tree_path = REPO_ROOT / f"{item['iqtree_prefix']}.treefile"
        iq_report_path = REPO_ROOT / f"{item['iqtree_prefix']}.iqtree"
        aln_entries = _read_fasta_entries(mafft_path)
        aln_len = len(aln_entries[0][2]) if aln_entries else 0
        tree_text = tree_path.read_text(encoding="utf-8").strip()
        best_model = ""
        log_l = ""
        if iq_report_path.is_file():
            rep_txt = iq_report_path.read_text(encoding="utf-8")
            m_mod = re.search(r"Best-fit model according to BIC:\s*(\S+)", rep_txt)
            m_ll = re.search(r"Log-likelihood of the tree:\s*([-\d.]+)", rep_txt)
            best_model = m_mod.group(1) if m_mod else ""
            log_l = m_ll.group(1) if m_ll else ""
        phylo_rows.append({
            "family_slug": fam,
            "n_taxa": len(aln_entries),
            "n_candidates": item["n_candidates"],
            "candidate_seq_ids": ";".join(item["candidate_ids"]),
            "aligned_length_cols": aln_len,
            "best_fit_model_bic": best_model,
            "log_likelihood": log_l,
            "ufboot_replicates": 1000,
            "mafft_sha256": sha256_file(mafft_path),
            "treefile_sha256": sha256_file(tree_path),
            "newick_length_chars": len(tree_text),
        })

    with PHYLO_SUMMARY_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(phylo_rows[0].keys()))
        w.writeheader()
        w.writerows(phylo_rows)

    print(f"summarize: {len(summary_rows)} MMseqs thresholds -> {MMSEQS_SUMMARY_CSV}; {len(phylo_rows)} phylogenies -> {PHYLO_SUMMARY_CSV}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare-cluster", action="store_true")
    ap.add_argument("--prepare-trees", action="store_true")
    ap.add_argument("--summarize", action="store_true")
    args = ap.parse_args()
    if args.prepare_cluster:
        prepare_cluster()
    elif args.prepare_trees:
        prepare_trees()
    elif args.summarize:
        summarize()
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
