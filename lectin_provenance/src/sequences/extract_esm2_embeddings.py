"""Extract offline GPU mean-pooled ESM-2 (t33_650M) protein embeddings.

Usage inside firesimulations/esm:2-cuda12.8-r1 (--gpus all):
  python -m lectin_provenance.src.sequences.extract_esm2_embeddings \
      --fastas lectin_provenance/data/sequences/blinded_ref_atlas.fasta \
               lectin_provenance/data/sequences/blinded_control_queries.fasta \
               lectin_provenance/data/sequences/clustering_input.fasta \
      --out lectin_provenance/data/sequences/esm2_embeddings.npz
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import torch
from transformers import AutoTokenizer, EsmForMaskedLM

MODEL_NAME = "facebook/esm2_t33_650M_UR50D"
MAX_AA_LEN = 1022


def read_fasta(path: Path) -> list[tuple[str, str]]:
    entries: list[tuple[str, str]] = []
    hdr, chunks = "", []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if hdr:
                entries.append((hdr.split()[0], "".join(chunks)))
            hdr = line[1:]
            chunks = []
        else:
            chunks.append(line)
    if hdr:
        entries.append((hdr.split()[0], "".join(chunks)))
    return entries


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastas", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch-size", type=int, default=16)
    args = ap.parse_args()

    unique: dict[str, str] = {}
    for fp in args.fastas:
        for sid, seq in read_fasta(Path(fp)):
            clean_seq = seq[:MAX_AA_LEN].replace("*", "").replace("J", "L")
            if sid not in unique and clean_seq:
                unique[sid] = clean_seq

    ids = sorted(unique)
    seqs = [unique[k] for k in ids]
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
    model = EsmForMaskedLM.from_pretrained(MODEL_NAME).to(device).eval()

    embs = np.zeros((len(ids), 1280), dtype=np.float32)
    with torch.inference_mode():
        for start in range(0, len(seqs), args.batch_size):
            batch_seqs = seqs[start : start + args.batch_size]
            tok = tokenizer(batch_seqs, return_tensors="pt", padding=True, truncation=True, max_length=1024).to(device)
            out = model(**tok, output_hidden_states=True)
            hidden = out.hidden_states[-1].float()  # (B, L, 1280)
            attn = tok["attention_mask"]
            for i in range(len(batch_seqs)):
                # Residue positions skip [CLS] (idx 0) and trailing [EOS]/pads
                n_tok = int(attn[i].sum().item())
                res_vecs = hidden[i, 1 : max(2, n_tok - 1)]
                vec = res_vecs.mean(dim=0).cpu().numpy()
                norm = np.linalg.norm(vec)
                embs[start + i] = vec / (norm if norm > 0 else 1.0)

    assert np.isfinite(embs).all(), "Non-finite ESM-2 embeddings produced"
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out_path, seq_ids=np.array(ids), embeddings=embs, model=np.array([MODEL_NAME]))
    print(f"ESM-2 ({MODEL_NAME}, device={device.type}): {len(ids)} x {embs.shape[1]} -> {out_path}")


if __name__ == "__main__":
    main()
