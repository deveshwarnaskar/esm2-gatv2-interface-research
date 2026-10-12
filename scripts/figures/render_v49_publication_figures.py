#!/usr/bin/env python3
"""Render V49 publication figures from committed frozen aggregate results only.

This script does not load raw biological sequences or protected holdout data and does
not perform model selection, tuning, or new scientific scoring. It renders the
already-frozen aggregate values documented in the V49 evidence package.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def save(fig, outdir: Path, stem: str) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(outdir / f"{stem}.svg", format="svg", bbox_inches="tight")
    fig.savefig(outdir / f"{stem}.pdf", format="pdf", bbox_inches="tight")
    plt.close(fig)


def architecture(outdir: Path) -> None:
    fig, ax = plt.subplots(figsize=(12, 7))
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 8)
    ax.axis("off")
    boxes = {
        "sources": (1.1, 6.5, "Measured sibling-context\nmutation landscapes"),
        "seqs": (1.1, 4.6, "Partner/context\nsequences"),
        "cal": (1.1, 2.5, "Sparse target\ncalibration panel"),
        "gate": (5.0, 5.3, "Source-only reliability gate\nsequence distance vs\nlandscape distance"),
        "acst": (5.0, 2.4, "ACST selector\nexperimental-only transfer"),
        "sact": (8.3, 4.2, "SACT selector\ncalibration + sequence"),
        "decision": (8.3, 1.8, "Conservative decision\nSACT only if eligible\nand source-inner better"),
        "out": (11.0, 1.8, "Predict unseen\ntarget remainder"),
    }
    for x, y, label in boxes.values():
        ax.text(
            x,
            y,
            label,
            ha="center",
            va="center",
            bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="black"),
            fontsize=10,
        )

    def arrow(a: str, b: str, text: str | None = None) -> None:
        x1, y1, _ = boxes[a]
        x2, y2, _ = boxes[b]
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="->"))
        if text:
            ax.text((x1 + x2) / 2, (y1 + y2) / 2 + 0.12, text, ha="center", fontsize=8)

    for a, b in (
        ("sources", "gate"),
        ("seqs", "gate"),
        ("sources", "acst"),
        ("cal", "acst"),
        ("sources", "sact"),
        ("seqs", "sact"),
        ("cal", "sact"),
        ("acst", "decision"),
        ("sact", "decision"),
        ("decision", "out"),
    ):
        arrow(a, b)
    arrow("gate", "decision", "eligibility")
    ax.text(6, 7.55, "RA-SACT frozen V49 data flow", ha="center", fontsize=14)
    ax.text(
        6,
        0.35,
        "Target evaluation outcomes are never used for gating, candidate selection, or calibration design.",
        ha="center",
        fontsize=9,
    )
    save(fig, outdir, "Figure1_RA_SACT_architecture")


def cross_regime(outdir: Path) -> None:
    labels = [
        "JUN\nRA-SACT",
        "JUN\nACST",
        "SH3\nRA-SACT",
        "SH3\nAlways SACT",
        "Cyclin\nRA-SACT",
        "Cyclin\nSACT",
        "KRAS\nRA-SACT",
        "KRAS\nAlways SACT",
    ]
    values = [
        0.6309003079,
        0.6152611202,
        0.7661099865,
        0.7587466262,
        0.8579108844,
        0.7843338153,
        0.7301910344,
        0.7319669789,
    ]
    fig, ax = plt.subplots(figsize=(13, 6))
    x = np.arange(len(labels))
    ax.bar(x, values)
    ax.set_xticks(x, labels)
    ax.set_ylabel("Spearman correlation")
    ax.set_ylim(0.58, 0.90)
    ax.set_title("RA-SACT across sequence-helpful and protection regimes")
    for i, value in enumerate(values):
        ax.text(i, value + 0.004, f"{value:.3f}", ha="center", fontsize=8)
    ax.text(0.5, 0.592, "JUN Δ=+0.01564; 95% CI [0.00813, 0.02395]", ha="center", fontsize=8)
    ax.text(4.5, 0.592, "Cyclin: gate ineligible; RA-SACT = ACST", ha="center", fontsize=8)
    ax.text(6.5, 0.608, "KRAS retrospective: gate ineligible 0/6; RA-SACT = ACST", ha="center", fontsize=8)
    save(fig, outdir, "Figure2_cross_regime_performance")


def jun_ablation(outdir: Path) -> None:
    labels = ["RA-SACT", "Always SACT", "Gate removed", "Sequence only", "ACST", "Calibration only", "Consensus"]
    values = [0.6309003079, 0.6309003079, 0.6309003079, 0.6285874740, 0.6152611202, 0.6128066686, 0.6127009802]
    fig, ax = plt.subplots(figsize=(11, 5.5))
    x = np.arange(len(labels))
    ax.bar(x, values)
    ax.set_xticks(x, labels, rotation=20, ha="right")
    ax.set_ylabel("Macro Spearman")
    ax.set_ylim(0.60, 0.636)
    ax.set_title("JUN/bZIP frozen mechanism ablation")
    for i, value in enumerate(values):
        ax.text(i, value + 0.0007, f"{value:.4f}", ha="center", fontsize=8)
    save(fig, outdir, "Figure3A_JUN_ablation")


def sh3_ablation(outdir: Path) -> None:
    labels = ["RA-SACT", "Experimental only", "Gate removed", "Calibration only", "Always SACT", "Consensus", "Sequence only"]
    values = [0.7661099865, 0.7661099865, 0.7648954116, 0.7599612011, 0.7587466262, 0.7576501350, 0.7562879555]
    fig, ax = plt.subplots(figsize=(11, 5.5))
    x = np.arange(len(labels))
    ax.bar(x, values)
    ax.set_xticks(x, labels, rotation=20, ha="right")
    ax.set_ylabel("Macro Spearman")
    ax.set_ylim(0.752, 0.769)
    ax.set_title("MYO3 SH3 frozen mechanism ablation")
    for i, value in enumerate(values):
        ax.text(i, value + 0.00035, f"{value:.4f}", ha="center", fontsize=8)
    save(fig, outdir, "Figure3B_SH3_ablation")


def chronology(outdir: Path) -> None:
    events = [
        ("Protocol freeze", "341b9186"),
        ("R1 integrity PASS", "run 38077871933"),
        ("Frozen ablation", "run 38112886403"),
        ("SH3 equivalence", "run 38139415543"),
        ("Cyclin prereg", "8a29a2a2"),
        ("Cyclin PASS", "run 38139315394"),
        ("KRAS retrospective", "run 38141108831"),
        ("Validation search", "closed"),
        ("Submission snapshot", "2026-10-12"),
    ]
    fig, ax = plt.subplots(figsize=(14, 4.8))
    ax.set_xlim(-0.5, len(events) - 0.5)
    ax.set_ylim(-1, 1)
    ax.axis("off")
    ax.hlines(0, 0, len(events) - 1)
    for i, (name, detail) in enumerate(events):
        ax.plot(i, 0, "o")
        y = 0.30 if i % 2 == 0 else -0.30
        ax.vlines(i, 0, y * 0.75)
        ax.text(i, y, f"{name}\n{detail}", ha="center", va="bottom" if y > 0 else "top", fontsize=8)
    ax.set_title("V49 evidence chronology and outer-score isolation", fontsize=13)
    save(fig, outdir, "Figure4_evidence_chronology")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--outdir", default="artifacts/v49_publication_figures")
    args = parser.parse_args()
    outdir = Path(args.outdir)
    architecture(outdir)
    cross_regime(outdir)
    jun_ablation(outdir)
    sh3_ablation(outdir)
    chronology(outdir)
    expected = {
        "Figure1_RA_SACT_architecture.svg",
        "Figure1_RA_SACT_architecture.pdf",
        "Figure2_cross_regime_performance.svg",
        "Figure2_cross_regime_performance.pdf",
        "Figure3A_JUN_ablation.svg",
        "Figure3A_JUN_ablation.pdf",
        "Figure3B_SH3_ablation.svg",
        "Figure3B_SH3_ablation.pdf",
        "Figure4_evidence_chronology.svg",
        "Figure4_evidence_chronology.pdf",
    }
    actual = {p.name for p in outdir.iterdir()}
    missing = expected - actual
    if missing:
        raise RuntimeError(f"missing rendered publication figures: {sorted(missing)}")
    print(f"rendered {len(expected)} publication figure files to {outdir}")


if __name__ == "__main__":
    main()
