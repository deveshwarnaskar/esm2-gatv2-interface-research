# What is actually finished?

**The research model is not finished. The initial computational mechanism works.**

| Question | Honest answer |
|---|---|
| Does the adapter run inside actual ESM-2? | Yes. |
| Can the graph change binder amino-acid logits? | Yes, tested. |
| Does a zero gate recover base ESM-2? | Yes, tested on official 8M weights. |
| Are common rotations/translations handled invariantly? | Yes, for the current distance features within numerical tolerance. |
| Do gradients reach the adapter while ESM stays frozen? | Yes, tested. |
| Has the adapter been trained on a real complex dataset? | No. |
| Does it improve held-out residue recovery or binding? | Unknown. |
| Does it beat ProteinMPNN, ESMC or LM-Design? | Unknown; full comparisons have not run. |
| Is the architecture first-ever or publication-ready? | Not established. |
| Is the proposed reliability-aware extension implemented? | No; see the research decision. |

An untrained module can change a prediction and make it worse. Passing software
tests proves implementation properties, not research success. The artificial
one-step training demonstration is not real-data training.

## What you can learn from today

`src/interface_esm/` is executable reference code. Its docstrings explain the
tensor shapes and point to original papers. Plain ESM-2, GAT and GATv2 controls
are runnable. The intra-binder structural comparator is a reduced PST-inspired
ablation, not published PST. ESMC and ProteinMPNN are integration interfaces
which raise an explicit error until connected to real external runners.

## What must happen next

1. Obtain and align a small real-complex dataset; lock homology-separated splits.
2. Train the existing simple adapter and matched GAT/mean-message controls.
3. Measure held-out gains and failures under realistic geometry errors.
4. Only if those results justify it, implement the reliability-aware extension
   and compare it with the simple adapter and strong published baselines.

The value of the project will come from answering these questions convincingly.
No code layout, architecture name or extra module can guarantee an exceptional
result, publication, competition win or internship outcome.
