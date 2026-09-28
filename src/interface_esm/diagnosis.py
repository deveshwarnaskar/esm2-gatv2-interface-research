"""PURPOSE: Predeclared validation-only geometry diagnosis with resumable runs.
BIOLOGICAL MEANING: Test whether native structure helps recover hidden residues,
without consuming the new final holdout while tuning architecture/optimization.
INPUT: Locked larger manifest, an exclusive study output directory.
OUTPUT: Protocol, run configs/checkpoints, summaries and a validation gate decision.
SHAPES: Per-example scores [M,20], ragged graph batches; one paired delta per family.
MATH: Select the smallest family-macro validation NLL, not the best old-test result.
Replicate selected graph/layer/LR across CA/frames and cross/intra/both at 3 seeds.
PREREQUISITES: Nested experimental decisions, selection bias, matched masks,
checkpoint resume, exploratory validation versus untouched final confirmation.
STUDY LOOP: Read protocol() and write the eight A, six B and 18 C configurations
on paper; predict which files can be read at each gate; run the synthetic
holdout-isolation test; explain why validation selection is optimistic.
STUDY SOURCE: docs/LEARNING_PATH.md and docs/EXPERIMENT_MATRIX.md.
SOURCES: https://github.com/pinder-org/pinder ; https://arxiv.org/abs/2105.14491
https://github.com/facebookresearch/esm ; structural adapter precedent:
https://proceedings.mlr.press/v202/zheng23a.html
"""

import argparse
from dataclasses import asdict, replace
import gc
import hashlib
import json
from pathlib import Path
from .training.diagnostic import DiagnosisConfig, fit
from .data.dataset import canonical_json, read_manifest, digest
from .evaluation.metrics import summarize_seeds


def source_hashes():
    root = Path(__file__).parent
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*.py"))
    }


def protocol(manifest_sha):
    return dict(
        schema_version=1,
        manifest_sha=manifest_sha,
        mask_seed=49317,
        question="Does richer/local geometric context improve masked native residue NLL?",
        connectivity=["8", "10", "12", "knn8"],
        geometry=["ca", "frames"],
        screen_seed=7,
        screen_epochs=2,
        layers=[1, 3, 5],
        learning_rates=[0.001, 0.003],
        replicate_seeds=[7, 17, 27],
        replicate_epochs=5,
        scopes=["cross", "intra", "both"],
        fixed_native_mask_cutoff=8.0,
        knn_cap_angstrom=16.0,
        knn_max=8,
        selection="validation family-macro canonical20 NLL; deterministic config-ID tie break",
        pass_rule="Each replicate validation delta < 0 and each family-bootstrap 95% upper bound < 0",
        final_holdout="never evaluated by this script; freeze candidate decision before a separate confirmation",
        interpretation="Exploratory validation selection; no publication, affinity or novelty claim",
        source_sha256=source_hashes(),
    )


def validation_gate(runs):
    """A predeclared conservative screen, not a statistical guarantee after selection."""
    return len(runs) == 3 and all(
        r["paired_validation"]["delta_nll"] < 0
        and r["paired_validation"]["ci95"][1] < 0
        for r in runs
    )


def run(manifest, output):
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    sha = read_manifest(manifest)["sha256"]
    spec = protocol(sha)
    path = output / "protocol.json"
    if path.exists():
        previous = json.loads(path.read_text())
        if previous != spec:
            raise ValueError(
                "Study protocol/source changed; use new output, never silently retune"
            )
    else:
        with path.open("x") as f:
            f.write(canonical_json(spec))
    completed = {}

    def execute(config):
        key = digest(asdict(config))[:16]
        folder = output / "runs" / key
        result = folder / "result.json"
        if result.exists():
            report = json.loads(result.read_text())
            if report["config"] != asdict(config) or report["manifest_sha"] != sha:
                raise ValueError("Saved run mismatch")
        else:
            last = folder / "last.pt"
            report = fit(
                manifest, folder, config, resume=last if last.exists() else None
            )
        completed[key] = report
        index = {
            k: dict(
                config=v["config"],
                paired_validation=v["paired_validation"],
                paired_train_probe=v["paired_train_probe"],
                wall_seconds=v["wall_seconds"],
            )
            for k, v in completed.items()
        }
        (output / "run_index.json").write_text(canonical_json(index))
        gc.collect()
        return key, report

    def choose(items):
        return min(
            items,
            key=lambda item: (item[1]["validation"]["family_macro"]["nll"], item[0]),
        )

    screen = []
    for geometry in spec["geometry"]:
        for connectivity in spec["connectivity"]:
            screen.append(
                execute(DiagnosisConfig(geometry=geometry, connectivity=connectivity))
            )
    _, chosen_graph = choose(screen)
    base = DiagnosisConfig(**chosen_graph["config"])
    knobs = []
    for layer in spec["layers"]:
        for lr in spec["learning_rates"]:
            knobs.append(execute(replace(base, after_layer=layer, learning_rate=lr)))
    _, chosen_knobs = choose(knobs)
    base = DiagnosisConfig(**chosen_knobs["config"])
    selection = dict(
        graph_config=chosen_graph["config"],
        shared_config=chosen_knobs["config"],
        reason="Only validation used; final holdout unscored",
    )
    (output / "screen_selection.json").write_text(canonical_json(selection))
    summaries = {}
    replicates = {}
    for scope in spec["scopes"]:
        for geometry in spec["geometry"]:
            group = []
            for seed in spec["replicate_seeds"]:
                key, report = execute(
                    replace(
                        base,
                        scope=scope,
                        geometry=geometry,
                        seed=seed,
                        epochs=spec["replicate_epochs"],
                    )
                )
                group.append(report)
            name = scope + "-" + geometry
            replicates[name] = group
            summary = summarize_seeds(
                [r["validation"] for r in group], group[0]["base_validation"]["rows"]
            )
            summary["passes_validation_gate"] = validation_gate(group)
            summary["configs"] = [r["config"] for r in group]
            summaries[name] = summary
            (output / "validation_summary.json").write_text(canonical_json(summaries))
    # Intra-only gains cannot establish target-interface utility. Consider only
    # cross/both for the eventual counterfactual candidate, while reporting all.
    eligible = [
        name
        for name, s in summaries.items()
        if not name.startswith("intra-") and s["passes_validation_gate"]
    ]
    winner = (
        min(eligible, key=lambda k: (summaries[k]["metrics"]["family_macro"]["nll"], k))
        if eligible
        else None
    )
    decision = dict(
        manifest_sha=sha,
        selected_candidate=winner,
        validation_gate_passed=winner is not None,
        holdout_evaluated=False,
        counterfactual_implemented=False,
        candidate_configs=summaries[winner]["configs"] if winner else [],
        reason=(
            "Candidate needs untouched confirmation"
            if winner
            else "No cross/both configuration met predeclared replicated validation criterion"
        ),
    )
    decision_path = output / "decision.json"
    if decision_path.exists() and json.loads(decision_path.read_text()) != decision:
        raise ValueError("Decision would change")
    decision_path.write_text(canonical_json(decision))
    print(canonical_json(decision), flush=True)
    return decision


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    run(a.manifest, a.output)
