#!/usr/bin/env python3
from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
import esm

MODEL_NAME = "esm2_t6_8M_UR50D"
LAYER = 6
CHUNK_LENGTH = 510
LOCAL_WINDOW = 510


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def batches(items: list[tuple[str, str]], max_items: int = 8, max_tokens: int = 4096):
    current: list[tuple[str, str]] = []
    tokens = 0
    for item in sorted(items, key=lambda x: len(x[1])):
        cost = len(item[1]) + 2
        if current and (len(current) >= max_items or tokens + cost > max_tokens):
            yield current
            current = []
            tokens = 0
        current.append(item)
        tokens += cost
    if current:
        yield current


def run_representations(model, alphabet, items: list[tuple[str, str]]):
    converter = alphabet.get_batch_converter()
    output: dict[str, np.ndarray] = {}
    with torch.no_grad():
        for batch in batches(items):
            labels, strings, tokens = converter(batch)
            result = model(tokens, repr_layers=[LAYER], return_contacts=False)
            reps = result["representations"][LAYER]
            for i, (label, sequence) in enumerate(batch):
                output[label] = reps[i, 1 : len(sequence) + 1].cpu().numpy().astype(np.float32)
    return output


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--split", required=True)
    parser.add_argument("--sequences", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()

    torch.set_num_threads(args.threads)
    split_path = Path(args.split)
    sequence_path = Path(args.sequences)
    split = json.loads(split_path.read_text())
    sequences_all = json.loads(sequence_path.read_text())["sequences"]

    accessions = sorted(
        {
            identifier
            for row in split["rows"]
            for identifier in (row["protein"], row["partner_1"], row["partner_0"])
        }
    )
    sequences = {accession: sequences_all[accession] for accession in accessions}

    # Assert the IntAct position is consistent with the resolved UniProt sequence before model work.
    case_map = {}
    for row in split["rows"]:
        key = row["case_key"]
        if key in case_map:
            continue
        sequence = sequences[row["protein"]]
        position = int(row["position"])
        observed = sequence[position - 1] if 1 <= position <= len(sequence) else None
        if observed != row["wt"]:
            raise ValueError(
                f"WT mismatch for {key}: expected {row['wt']}, observed {observed}, length {len(sequence)}"
            )
        case_map[key] = {
            "protein": row["protein"],
            "position": position,
            "wt": row["wt"],
            "mut": row["mut"],
        }

    model, alphabet = esm.pretrained.esm2_t6_8M_UR50D()
    model.eval()

    # Global representation: non-overlapping full-sequence chunks, weighted by residue count.
    global_items = []
    global_chunk_info = {}
    for accession, sequence in sequences.items():
        for start in range(0, len(sequence), CHUNK_LENGTH):
            chunk = sequence[start : start + CHUNK_LENGTH]
            label = f"GLOBAL|{accession}|{start}"
            global_items.append((label, chunk))
            global_chunk_info[label] = (accession, len(chunk))
    global_reps = run_representations(model, alphabet, global_items)
    accum = defaultdict(lambda: np.zeros(320, dtype=np.float64))
    weights = defaultdict(int)
    for label, residue_reps in global_reps.items():
        accession, length = global_chunk_info[label]
        accum[accession] += residue_reps.mean(axis=0, dtype=np.float64) * length
        weights[accession] += length
    global_matrix = np.stack(
        [(accum[accession] / weights[accession]).astype(np.float32) for accession in accessions]
    )

    # Mutation-centered local representation: one centered window per unique case.
    local_items = []
    local_info = {}
    for case_key, case in sorted(case_map.items()):
        sequence = sequences[case["protein"]]
        position0 = case["position"] - 1
        half = LOCAL_WINDOW // 2
        start = max(0, position0 - half)
        end = min(len(sequence), start + LOCAL_WINDOW)
        start = max(0, end - LOCAL_WINDOW)
        chunk = sequence[start:end]
        offset = position0 - start
        label = "LOCAL|" + hashlib.sha256(case_key.encode()).hexdigest()[:24]
        local_items.append((label, chunk))
        local_info[label] = (case_key, offset, start, end)
    local_reps = run_representations(model, alphabet, local_items)
    case_keys = sorted(case_map)
    site_vectors = {}
    window_vectors = {}
    local_spans = {}
    for label, residue_reps in local_reps.items():
        case_key, offset, start, end = local_info[label]
        site_vectors[case_key] = residue_reps[offset]
        lo = max(0, offset - 8)
        hi = min(len(residue_reps), offset + 9)
        window_vectors[case_key] = residue_reps[lo:hi].mean(axis=0).astype(np.float32)
        local_spans[case_key] = {"start_1based": start + 1, "end_1based": end, "site_offset_0based": offset}
    site_matrix = np.stack([site_vectors[key] for key in case_keys])
    window_matrix = np.stack([window_vectors[key] for key in case_keys])

    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        output_path,
        accessions=np.array(accessions, dtype=object),
        global_embeddings=global_matrix,
        case_keys=np.array(case_keys, dtype=object),
        local_site_embeddings=site_matrix,
        local_window_embeddings=window_matrix,
    )

    checkpoint_dir = Path.home() / ".cache" / "torch" / "hub" / "checkpoints"
    checkpoint = checkpoint_dir / "esm2_t6_8M_UR50D.pt"
    regression = checkpoint_dir / "esm2_t6_8M_UR50D-contact-regression.pt"
    metadata = {
        "schema_version": 1,
        "model": MODEL_NAME,
        "layer": LAYER,
        "embedding_dim": 320,
        "chunk_length": CHUNK_LENGTH,
        "local_window_length": LOCAL_WINDOW,
        "local_pool_radius": 8,
        "split_sha256": sha256(split_path),
        "sequence_payload_sha256": sha256(sequence_path),
        "checkpoint_sha256": sha256(checkpoint) if checkpoint.exists() else None,
        "contact_regression_sha256": sha256(regression) if regression.exists() else None,
        "accession_count": len(accessions),
        "case_count": len(case_keys),
        "wt_position_checks_passed": len(case_keys),
        "local_spans": local_spans,
        "novelty_claim": "NONE",
        "model_scores_seen": False,
    }
    metadata_path = Path(args.metadata)
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: metadata[k] for k in (
        "accession_count", "case_count", "wt_position_checks_passed", "checkpoint_sha256"
    )}, sort_keys=True))


if __name__ == "__main__":
    main()
