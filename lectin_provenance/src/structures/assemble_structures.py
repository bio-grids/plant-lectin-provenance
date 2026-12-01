"""Assemble 30-60 verified biological-assembly 3D lectin structures and AlphaFold DB models.

Preserves structural Ca2+/Mn2+ coordination and documents ordered bridging waters.
Usage: python -m lectin_provenance.src.structures.assemble_structures
"""

from __future__ import annotations

import csv
import json
import shutil
import time
import urllib.request
from pathlib import Path
from typing import Any

import gemmi

from lectin_provenance.src.io_utils import (
    REPO_ROOT,
    SEQ_CACHE,
    STRUCT_CACHE,
    STRUCT_DIR,
    TABLES_DIR,
    now_dhaka,
)
from lectin_provenance.src.sequences.build_reference_atlas import FIVE_TARGET_FOLDS, UNILEC_CLASS_MAP
from workflows.common.manifest import sha256_file

ATLAS_STRUCT_CSV = TABLES_DIR / "structure_atlas.csv"
STRUCT_MANIFEST_JSON = STRUCT_DIR / "structure_assembly_manifest.json"
REF_2026_11_19 = REPO_ROOT / "lectin_provenance" / "data" / "downloads" / "reference_structures"
USER_AGENT = "plant-lectin-provenance/1.0"

# Selected experimental PDBs for the 9 L1 candidates (lead structures first)
L1_CANDIDATE_PDBS: list[tuple[str, str, str, list[str]]] = [
    ("DLLII", "B3EWQ9", "Legume L-type", ["3UJQ", "3UJO", "3UL2", "3UK9"]),
    ("FRIL", "Q9ZTA9", "Legume L-type", ["1QMO", "9VBW"]),
    ("TCSL", "U3KRF8", "Ricin-B", ["4HR6", "5Y42", "5Y97"]),
    ("MCL", "B7X8M2", "Ricin-B", ["4ZLB", "4ZGR", "4Z8S"]),
    ("JACALIN", "P18670", "Jacalin-related", ["1M26", "1JAC", "1PXD"]),
    ("PEA", "P02867", "Legume L-type", ["2BQP", "1BQP", "1OFS"]),
    ("PNA", "P02872", "Legume L-type", ["1CR7", "1BZW", "2PEL"]),
    ("SBA", "P05046", "Legume L-type", ["1SBD", "1G9F", "2SBA"]),
    ("LCA", "P02870", "Legume L-type", ["1LEM", "1LEN", "2LAL"]),
]

SOLVENT_OR_BUFFER = {
    "HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "MPD", "DMS",
    "ACT", "ACY", "FMT", "TRS", "EPE", "MES", "CIT", "NA", "CL", "K", "MG", "ZN",
    "BR", "IOD", "ACE", "NH4", "NO3", "AZI", "BME", "DTT",
}
METALS = {"CA", "MN"}


def _download_bytes(url: str, timeout: int = 30, retries: int = 3) -> bytes:
    last_err: Exception | None = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:  # noqa: BLE001
            last_err = exc
            time.sleep(0.5 * (i + 1))
    raise RuntimeError(f"Download failed for {url}: {last_err}")


def fetch_rcsb_assembly(pdb_id: str, cache_dir: Path) -> tuple[Path, str]:
    """Return local path to biological assembly 1 mmCIF and source note."""
    pdb = pdb_id.upper()
    existing = REF_2026_11_19 / f"{pdb}-assembly1.cif"
    dest = cache_dir / f"{pdb}-assembly1.cif"
    if existing.is_file() and not dest.is_file():
        shutil.copy2(existing, dest)
    if dest.is_file():
        return dest, "rcsb_assembly1_cached"

    asm_url = f"https://files.rcsb.org/download/{pdb}-assembly1.cif"
    try:
        dest.write_bytes(_download_bytes(asm_url))
        return dest, "rcsb_assembly1"
    except Exception:
        # Cryo-EM or single-assembly entries sometimes deposit only {PDB}.cif
        au_path = cache_dir / f"{pdb}.cif"
        if not au_path.is_file():
            au_path.write_bytes(_download_bytes(f"https://files.rcsb.org/download/{pdb}.cif"))
        st = gemmi.read_structure(str(au_path))
        if st.assemblies:
            asm_st = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.AddNumber)
            out_st = gemmi.Structure()
            out_st.name = st.name
            out_st.cell = st.cell
            out_st.spacegroup_hm = st.spacegroup_hm
            out_st.add_model(asm_st, pos=0)
            out_st.make_mmcif_document().write_file(str(dest))
        else:
            shutil.copy2(au_path, dest)
        return dest, "rcsb_cif_fallback"


def fetch_afdb_cif(uniprot_acc: str, cache_dir: Path) -> Path | None:
    """Fetch AlphaFold DB predicted structure mmCIF if available."""
    dest = cache_dir / f"AF-{uniprot_acc}.cif"
    if dest.is_file():
        return dest
    meta_path = cache_dir / f"AF-{uniprot_acc}.json"
    if not meta_path.is_file():
        try:
            raw = _download_bytes(f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_acc}")
            meta_path.write_bytes(raw)
        except Exception:
            return None
    preds = json.loads(meta_path.read_text(encoding="utf-8"))
    if not isinstance(preds, list) or not preds:
        return None
    cif_url = preds[0].get("cifUrl")
    if not cif_url:
        return None
    dest.write_bytes(_download_bytes(cif_url))
    return dest


def inspect_assembly(cif_path: Path) -> dict[str, Any]:
    """Inspect chains, Ca2+/Mn2+ sites, ligands, and ordered bridging waters via gemmi."""
    st = gemmi.read_structure(str(cif_path))
    model = st[0]
    poly_chains = [ch.name for ch in model if ch.get_polymer().length() >= 15]
    n_residues = sum(len(ch.get_polymer()) for ch in model)

    ca_count = 0
    mn_count = 0
    ligand_names: set[str] = set()
    ligand_atoms: list[gemmi.Position] = []
    water_atoms: list[gemmi.Position] = []

    for ch in model:
        for res in ch:
            if res.entity_type == gemmi.EntityType.Water or res.name in {"HOH", "WAT", "DOD"}:
                for at in res:
                    water_atoms.append(at.pos)
            elif res.name == "CA":
                ca_count += 1
                for at in res:
                    ligand_atoms.append(at.pos)
            elif res.name == "MN":
                mn_count += 1
                for at in res:
                    ligand_atoms.append(at.pos)
            elif res.entity_type == gemmi.EntityType.NonPolymer and res.name not in SOLVENT_OR_BUFFER:
                ligand_names.add(res.name)
                for at in res:
                    ligand_atoms.append(at.pos)

    bridging_waters = 0
    for wpos in water_atoms:
        if any(wpos.dist(lpos) <= 3.5 for lpos in ligand_atoms):
            bridging_waters += 1

    return {
        "n_chains": len(poly_chains),
        "chain_ids": ";".join(poly_chains),
        "n_polymer_residues": n_residues,
        "ca_ions": ca_count,
        "mn_ions": mn_count,
        "ligands": ";".join(sorted(ligand_names)) if ligand_names else "apo",
        "total_waters": len(water_atoms),
        "bridging_waters_3_5A": bridging_waters,
    }


def select_heldout_unilectin(exclude_accs: set[str], cache_dir: Path, target_count: int = 18) -> list[dict[str, str]]:
    """Select >=15 non-redundant UniLectin3D complexes disjoint from L1 candidates with AFDB coverage."""
    ul_raw = json.loads((SEQ_CACHE / "unilectin3d_plant_lectins.json").read_text(encoding="utf-8"))
    header, body = ul_raw[0], ul_raw[1:]
    rows = [dict(zip(header, r)) for r in body]

    # Pick highest-resolution structure per unique UniProt accession across the 5 target folds
    best_per_acc: dict[str, dict[str, Any]] = {}
    for r in rows:
        acc = (r.get("uniprot") or "").strip()
        pdb = (r.get("pdb") or "").strip().upper()
        fold = UNILEC_CLASS_MAP.get(r.get("class") or "", "Other plant lectin")
        if not acc or acc in exclude_accs or acc == "Undefined" or not pdb or fold not in FIVE_TARGET_FOLDS:
            continue
        try:
            res = float(r.get("resolution") or 99.0)
        except ValueError:
            res = 99.0
        if acc not in best_per_acc or res < best_per_acc[acc]["resolution"]:
            best_per_acc[acc] = {
                "uniprot_accession": acc,
                "pdb_id": pdb,
                "fold_family": fold,
                "species": r.get("species", ""),
                "resolution": res,
            }

    # Round-robin across the 5 folds to balance held-out coverage
    by_fold: dict[str, list[dict[str, Any]]] = {f: [] for f in FIVE_TARGET_FOLDS}
    for item in best_per_acc.values():
        by_fold[item["fold_family"]].append(item)
    for f in by_fold:
        by_fold[f].sort(key=lambda x: (x["resolution"], x["pdb_id"]))

    selected: list[dict[str, str]] = []
    idx = 0
    while len(selected) < target_count:
        added_round = False
        for f in FIVE_TARGET_FOLDS:
            if idx < len(by_fold[f]) and len(selected) < target_count:
                cand = by_fold[f][idx]
                if fetch_afdb_cif(cand["uniprot_accession"], cache_dir) is not None:
                    selected.append({
                        "candidate_id": f"HELDOUT_{cand['pdb_id']}",
                        "uniprot_accession": cand["uniprot_accession"],
                        "fold_family": cand["fold_family"],
                        "pdb_id": cand["pdb_id"],
                        "species": cand["species"],
                        "resolution": str(cand["resolution"]),
                    })
                    added_round = True
        idx += 1
        if not added_round and idx > max((len(v) for v in by_fold.values()), default=0):
            break
    return selected


def main() -> None:
    STRUCT_DIR.mkdir(parents=True, exist_ok=True)
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    STRUCT_CACHE.mkdir(parents=True, exist_ok=True)

    atlas_rows: list[dict[str, Any]] = []
    manifest_records: list[dict[str, Any]] = []

    # 1. Assemble L1 candidate biological assemblies + AFDB models
    l1_accs = {acc for _, acc, _, _ in L1_CANDIDATE_PDBS}
    for cid, acc, fold, pdbs in L1_CANDIDATE_PDBS:
        af_path = fetch_afdb_cif(acc, STRUCT_CACHE)
        for rank_idx, pdb in enumerate(pdbs):
            cif_path, src_note = fetch_rcsb_assembly(pdb, STRUCT_CACHE)
            info = inspect_assembly(cif_path)
            is_lead = rank_idx == 0
            atlas_rows.append({
                "structure_id": f"{cid}_{pdb}",
                "candidate_id": cid,
                "cohort": "L1_candidate",
                "is_lead_assembly": is_lead,
                "uniprot_accession": acc,
                "fold_family": fold,
                "pdb_id": pdb,
                "source": src_note,
                "afdb_available": af_path is not None,
                **info,
                "cif_sha256": sha256_file(cif_path),
            })
            manifest_records.append({
                "structure_id": f"{cid}_{pdb}",
                "cohort": "L1_candidate",
                "cif_cache_path": cif_path.relative_to(REPO_ROOT).as_posix(),
                "cif_sha256": sha256_file(cif_path),
                "afdb_cache_path": af_path.relative_to(REPO_ROOT).as_posix() if af_path else None,
                "afdb_sha256": sha256_file(af_path) if af_path else None,
            })

    # 2. Assemble >= 18 disjoint held-out UniLectin3D complexes for the AlphaFold DB control
    heldout = select_heldout_unilectin(l1_accs, STRUCT_CACHE, target_count=18)
    for item in heldout:
        pdb = item["pdb_id"]
        acc = item["uniprot_accession"]
        cif_path, src_note = fetch_rcsb_assembly(pdb, STRUCT_CACHE)
        af_path = fetch_afdb_cif(acc, STRUCT_CACHE)
        info = inspect_assembly(cif_path)
        atlas_rows.append({
            "structure_id": f"HELDOUT_{pdb}",
            "candidate_id": item["candidate_id"],
            "cohort": "heldout_control",
            "is_lead_assembly": True,
            "uniprot_accession": acc,
            "fold_family": item["fold_family"],
            "pdb_id": pdb,
            "source": src_note,
            "afdb_available": af_path is not None,
            **info,
            "cif_sha256": sha256_file(cif_path),
        })
        manifest_records.append({
            "structure_id": f"HELDOUT_{pdb}",
            "cohort": "heldout_control",
            "cif_cache_path": cif_path.relative_to(REPO_ROOT).as_posix(),
            "cif_sha256": sha256_file(cif_path),
            "afdb_cache_path": af_path.relative_to(REPO_ROOT).as_posix() if af_path else None,
            "afdb_sha256": sha256_file(af_path) if af_path else None,
        })

    with ATLAS_STRUCT_CSV.open("w", newline="", encoding="utf-8") as h:
        w = csv.DictWriter(h, fieldnames=list(atlas_rows[0].keys()))
        w.writeheader()
        w.writerows(atlas_rows)

    manifest = {
        "task": "structure_assembly",
        "assembled_at": now_dhaka().isoformat(timespec="seconds"),
        "total_structures": len(atlas_rows),
        "l1_structures": sum(1 for r in atlas_rows if r["cohort"] == "L1_candidate"),
        "heldout_structures": sum(1 for r in atlas_rows if r["cohort"] == "heldout_control"),
        "atlas_csv_sha256": sha256_file(ATLAS_STRUCT_CSV),
        "records": manifest_records,
    }
    STRUCT_MANIFEST_JSON.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"{manifest['total_structures']} biological assemblies ({manifest['l1_structures']} L1 + {manifest['heldout_structures']} held-out) -> {ATLAS_STRUCT_CSV}")


if __name__ == "__main__":
    main()
