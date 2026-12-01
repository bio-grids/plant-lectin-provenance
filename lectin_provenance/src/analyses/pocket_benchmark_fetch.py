"""Network stage for the expanded AlphaFold DB pocket benchmark (stdlib only; run on the host).

  python3 pocket_benchmark_fetch.py meta       # RCSB metadata for every PDB id in the plant atlas
  python3 pocket_benchmark_fetch.py download   # assembly mmCIF + AlphaFold DB mmCIF for the selected set
Only public accession / PDB identifiers are sent.
"""
import csv, json, sys, time, urllib.request, urllib.error
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "lectin_provenance/data/downloads/structures"
STUDY = ROOT / "lectin_provenance"
GQL = "https://data.rcsb.org/graphql"
Q = """Query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date}
 rcsb_entry_info{resolution_combined experimental_method} nonpolymer_entities{nonpolymer_comp{chem_comp{id}}}}}"""


def get(url, retries=3, binary=True):
    for i in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "lectin-benchmark/1.0"}), timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            time.sleep(2 * (i + 1))
        except Exception:
            time.sleep(2 * (i + 1))
    return None


def meta():
    rows = list(csv.DictReader(open(STUDY / "outputs/tables/unilectin3d_plant_atlas.csv")))
    ids = sorted({i.strip().upper() for r in rows for i in r["pdb_ids"].replace(",", ";").split(";") if i.strip()})
    out = {}
    for k in range(0, len(ids), 60):
        chunk = ids[k:k + 60]
        req = urllib.request.Request(GQL, data=json.dumps({"query": Q, "variables": {"ids": chunk}}).encode(),
                                     headers={"Content-Type": "application/json", "User-Agent": "lectin-benchmark/1.0"})
        for attempt in range(3):
            try:
                d = json.load(urllib.request.urlopen(req, timeout=90))
                for e in d["data"]["entries"] or []:
                    if e:
                        out[e["rcsb_id"]] = {"released": e["rcsb_accession_info"]["initial_release_date"],
                                             "resolution": (e["rcsb_entry_info"]["resolution_combined"] or [None])[0],
                                             "method": e["rcsb_entry_info"]["experimental_method"],
                                             "ligands": sorted({n["nonpolymer_comp"]["chem_comp"]["id"] for n in (e["nonpolymer_entities"] or [])})}
                break
            except Exception as ex:
                print("retry", ex); time.sleep(3)
    (OUT / "rcsb_metadata.json").write_text(json.dumps(out, indent=1))
    print("metadata for", len(out), "of", len(ids), "PDB ids")


def download():
    sel = list(csv.DictReader(open(STUDY / "outputs/article_tables/pocket_benchmark_selected.csv")))
    ok = 0
    for r in sel:
        pdb, acc = r["pdb_id"], r["uniprot_accession"]
        f1, f2 = OUT / f"{pdb}-assembly1.cif", OUT / f"AF-{acc}.cif"
        if not f1.exists():
            b = get(f"https://files.rcsb.org/download/{pdb}-assembly1.cif")
            if b: f1.write_bytes(b)
        if not f2.exists():
            meta_b = get(f"https://alphafold.ebi.ac.uk/api/prediction/{acc}")
            if meta_b:
                m = json.loads(meta_b)[0]
                url = m.get("cifUrl")
                b = get(url) if url else None
                if b:
                    f2.write_bytes(b); (OUT / f"AF-{acc}.json").write_text(json.dumps({k: m.get(k) for k in ("entryId", "latestVersion", "modelCreatedDate", "cifUrl")}))
        ok += f1.exists() and f2.exists()
        print(pdb, acc, f1.exists(), f2.exists(), flush=True)
    print("complete pairs:", ok, "of", len(sel))


if __name__ == "__main__":
    {"meta": meta, "download": download}[sys.argv[1]]()
