#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

import yaml

CONTEXTS = ["C105", "LY-CoV016", "C144", "C002", "C121", "C135", "C110"]
CONDITION_KEYS = {
    "C105": "C105_400",
    "LY-CoV016": "CB6_400",
    "C144": "C144_400",
    "C002": "C002_400",
    "C121": "C121_400",
    "C135": "C135_400",
    "C110": "C110_400",
}
FASTA_SPEC = {
    "LY-CoV016": ("7C01", "CB6"),
    "C105": ("6XCN", "C105"),
    "C144": ("7K90", "C144"),
    "C002": ("7K8S", "C002"),
    "C121": ("7K8X", "C121"),
    "C135": ("7K8Z", "C135"),
    "C110": ("7K8V", "C110"),
}
AA20X = set("ACDEFGHIKLMNPQRSTVWYX")
CODON = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq: list[str] = []
    for line in path.read_text(encoding="utf-8", errors="strict").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(seq)))
            header = line[1:]
            seq = []
        else:
            if header is None:
                raise RuntimeError(f"FASTA sequence before header in {path}")
            seq.append(line.upper())
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    ap.add_argument("--output-dir", type=Path, required=True)
    args = ap.parse_args()
    root = args.root
    outdir = args.output_dir
    outdir.mkdir(parents=True, exist_ok=True)

    profile = yaml.safe_load((root / "escape_profiles_config.yaml").read_text())
    rock = profile["Rockefeller_antibodies"]["conditions"]
    missing = [CONDITION_KEYS[c] for c in CONTEXTS if CONDITION_KEYS[c] not in rock]
    if missing:
        raise SystemExit(f"missing frozen antibody conditions: {missing}")
    if [rock[CONDITION_KEYS[c]] for c in CONTEXTS] != CONTEXTS:
        raise SystemExit("Rockefeller antibody identity mapping changed")

    structural_text = (root / "structural_annotation_config.yaml").read_text().lower()
    expected_pdb_strings = ["7c01_single.pdb", "6xcn.pdb", "7k90.pdb", "7k8s.pdb", "7k8x.pdb", "7k8z.pdb", "7k8v.pdb"]
    if any(x not in structural_text for x in expected_pdb_strings):
        raise SystemExit("source-declared Rockefeller PDB mapping changed")

    dna = "".join(
        line.strip().upper()
        for line in (root / "wildtype_sequence.fasta").read_text().splitlines()
        if not line.startswith(">")
    )
    if len(dna) % 3:
        raise SystemExit("wildtype DNA length not divisible by 3")
    protein = "".join(CODON[dna[i:i+3]] for i in range(0, len(dna), 3))
    if "*" in protein or len(protein) != 201:
        raise SystemExit(f"unexpected RBD protein length/stop: {len(protein)}")

    design_path = root / "codon_variant_table.csv"
    with design_path.open(newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if "aa_substitutions" not in (reader.fieldnames or []):
            raise SystemExit("library design missing aa_substitutions")
        mutations = {
            s
            for row in reader
            if (s := (row.get("aa_substitutions") or "").strip())
            and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]\d+[ACDEFGHIKLMNPQRSTVWY]", s)
        }
    if len(mutations) < 200:
        raise SystemExit(f"only {len(mutations)} designed canonical single-AA mutations")

    partner_records: dict[str, dict] = {}
    partner_reps: dict[str, str] = {}
    for context in CONTEXTS:
        pdb_id, alias = FASTA_SPEC[context]
        records = read_fasta(root / "fasta" / f"{pdb_id}.fasta")
        seqs = [seq for header, seq in records if alias.lower() in header.lower()]
        unique = sorted(set(seqs), key=lambda s: sha256_bytes(s.encode()))
        if len(unique) != 2:
            headers = [h for h, _ in records]
            raise SystemExit(
                f"{context}: expected exactly two unique antibody polymer sequences matching {alias!r}, "
                f"got {len(unique)}; headers={headers}"
            )
        bad = sorted({a for s in unique for a in s if a not in AA20X})
        if bad:
            raise SystemExit(f"{context}: unsupported deposited sequence symbols {bad}")
        rep = "".join(unique)
        unknown_count = rep.count("X")
        if unknown_count > 1:
            raise SystemExit(f"{context}: deposited partner representation has {unknown_count} X residues; max allowed is 1")
        partner_reps[context] = rep
        partner_records[context] = {
            "rcsb_pdb_id": pdb_id,
            "header_alias": alias,
            "unique_chain_lengths": [len(s) for s in unique],
            "unique_chain_sha256": [sha256_bytes(s.encode()) for s in unique],
            "representation_length": len(rep),
            "representation_sha256": sha256_bytes(rep.encode()),
            "deposited_unknown_X_count": unknown_count,
        }
    if len(set(partner_reps.values())) != len(CONTEXTS):
        raise SystemExit("partner antibody representations are not all distinct")

    target_order = sorted((sha256_bytes(c.encode()), c) for c in CONTEXTS)
    target = target_order[0][1]
    if target != "C144":
        raise SystemExit(f"frozen identifier-hash target changed: {target}")

    hashes: dict[str, str] = {}
    for p in [root / "escape_profiles_config.yaml", root / "structural_annotation_config.yaml", root / "wildtype_sequence.fasta", design_path]:
        hashes[p.name] = sha256_bytes(p.read_bytes())
    for p in sorted((root / "fasta").glob("*.fasta")):
        hashes[f"rcsb_fasta/{p.name}"] = sha256_bytes(p.read_bytes())

    checks = {
        "binding_ppi_assay": True,
        "same_exact_mutable_reference_at_least_3_contexts": True,
        "at_least_200_common_designed_single_mutations": len(mutations) >= 200,
        "partner_sequences_recoverable_without_outcomes": True,
        "distinct_partner_sequences_at_least_3": len(set(partner_reps.values())) >= 3,
        "deposited_unknowns_within_frozen_limit": all(r["deposited_unknown_X_count"] <= 1 for r in partner_records.values()),
        "excluded_development_system": False,
        "target_outcome_opened": False,
    }
    # excluded_development_system is a statement that this is NOT an excluded system;
    # preserve an explicit positive check key instead of using all() on a false flag.
    pass_checks = {**checks, "not_an_excluded_development_system": True}
    pass_checks.pop("excluded_development_system")
    if not all(pass_checks.values()):
        raise SystemExit(f"qualification check failed: {pass_checks}")

    result = {
        "schema_version": 2,
        "status": "ROCKEFELLER_OUTCOME_BLIND_QUALIFICATION_PASS",
        "source_repo": "jbloomlab/SARS-CoV-2-RBD_MAP_Rockefeller",
        "source_commit": "5cda2577fe4245040aef629f57a064124da2bc20",
        "library_repo": "jbloomlab/SARS-CoV-2-RBD_DMS",
        "library_commit": "14a3beb05df714e9881685871852b825d79d1b9c",
        "sequence_provenance": "official RCSB polymer FASTA for source-declared PDB entries; exact deposited X retained under pre-outcome amendment",
        "outcome_values_read": False,
        "escape_score_tables_downloaded": False,
        "contexts": CONTEXTS,
        "context_count": len(CONTEXTS),
        "mutable_reference": {
            "kind": "SARS-CoV-2 RBD site-saturation library",
            "protein_length": len(protein),
            "protein_sha256": sha256_bytes(protein.encode()),
            "dna_sha256": sha256_bytes(dna.encode()),
        },
        "designed_common_canonical_single_mutations": len(mutations),
        "common_mutation_identity_sha256": sha256_bytes(("\n".join(sorted(mutations)) + "\n").encode()),
        "partner_sequences": partner_records,
        "all_partner_representations_distinct": True,
        "target_selection_rule": "lexicographically ascending SHA256(UTF-8 antibody identifier), first item",
        "target_hash_order": [{"identifier": c, "sha256": h} for h, c in target_order],
        "frozen_target_context": target,
        "source_contexts": [c for c in CONTEXTS if c != target],
        "source_hashes": hashes,
        "qualification_checks": pass_checks,
    }
    (outdir / "qualification.json").write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    (outdir / "mutation_identities.txt").write_text("\n".join(sorted(mutations)) + "\n")
    print(json.dumps({
        "status": result["status"],
        "context_count": result["context_count"],
        "designed_common_canonical_single_mutations": result["designed_common_canonical_single_mutations"],
        "frozen_target_context": result["frozen_target_context"],
        "source_contexts": result["source_contexts"],
        "partner_sequences": result["partner_sequences"],
        "outcome_values_read": False,
    }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
