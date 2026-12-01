"""Run the deterministic Python steps of the sequence stage in dependency order.

Sequence-clustering/tree tools run in ``firesimulations/phylo:1.0-r1`` and GPU ESM-2 embeddings run in
``firesimulations/esm:2-cuda12.8-r1`` prior to ``--finalize``:
  1. ``python -m lectin_provenance.src.run_stage_b --prepare-all``
  2. Host runs ``firesimulations/phylo:1.0-r1`` (``mmseqs``, ``mafft``, ``iqtree2``) and
     ``firesimulations/esm:2-cuda12.8-r1`` (``extract_esm2_embeddings``)
  3. ``python -m lectin_provenance.src.run_stage_b --finalize``
"""

from __future__ import annotations

import argparse

from lectin_provenance.src.sequences import (
    assign_identity,
    audit_constructs_and_risks,
    blinded_negative_control,
    build_reference_atlas,
    fetch_sequences,
    freeze_sequence_gate,
    run_phylogeny,
)


def prepare_all() -> None:
    fetch_sequences.main()
    assign_identity.main()
    build_reference_atlas.main()
    audit_constructs_and_risks.main()
    run_phylogeny.prepare_cluster()


def finalize() -> None:
    run_phylogeny.summarize()
    blinded_negative_control.evaluate()
    freeze_sequence_gate.main()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prepare-all", action="store_true")
    ap.add_argument("--prepare-trees-and-blinded", action="store_true")
    ap.add_argument("--finalize", action="store_true")
    args = ap.parse_args()
    if args.prepare_all:
        prepare_all()
    elif args.prepare_trees_and_blinded:
        run_phylogeny.prepare_trees()
        blinded_negative_control.prepare()
    elif args.finalize:
        finalize()
    else:
        finalize()


if __name__ == "__main__":
    main()
