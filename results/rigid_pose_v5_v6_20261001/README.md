# Exploratory physical-pose feasibility after independent reconstruction

The original V1–V4 failed feasibility gates on the development data remain
unaltered. This new score-blind geometry exercise uses the already locked
post-release 64-family manifest and its fixed mask positions. Neither native
labels nor model NLLs influence the rigid transform search. It is an
**exploratory control-development phase**, not an independent model test.

V5 rotates/translates the entire observed binder chain as one rigid body and
requires an exact match of the *full* native receiving-interface residue set,
8 Å edge-count error <=20%, masked-receiver mean degree error <=1, maximum
contact-distance decile error <=1.5 Å, native/decoy edge Jaccard <=0.5,
minimum interchain Cα distance >=4 Å and native-interface RMS displacement
>=3.5 Å. Among 512 deterministic trials per complex, **0/64** pass. Even the
best candidate has the exact full interface receiver mask in only 2/64.

V6 changes just the matching rule: every **fixed scored residue** must remain
in the 8 Å interface and the total number of interface receiver residues may
vary by <=20%. All other gates remain fixed. **32/64** pass the Cα geometry
screen, including **28/59** in the predeclared shorter-domain sensitivity set.
The first eight eligible Cα candidates per family are archived. This relaxed
control changes some unscored interface residues and must be described as
such when interpreting a future model contrast.

The 32 were **not physically qualified**. [Actions run 36846226098](https://github.com/deveshwarnaskar/esm2-gatv2-interface-research/actions/runs/36846226098) fetched
the original biological-assembly mmCIF bytes and verifies their hashes. It
then checks all heavy atoms (including side-chain alternates) in up to eight
fixed Cα candidates per family, requiring minimum interchain heavy-atom
distance >=2.2 Å and the number of <5 Å heavy-atom contacts within 70–130%
of native. It retains only the first passing pose and reports every failure.
These gates screen major clashes and contact-density mismatch; they do not
prove an energetically stable alternative binding mode. **Zero of 32** pass:
67 fixed Cα candidates have heavy-atom clashes (median nearest-atom distance
0.78 Å, maximum 1.86 Å), and the sole clash-free candidate has only 49.8% of
the native <5 Å heavy-atom contacts. The raw per-example and per-candidate
failure ledger is `all_atom_audit.json`. No native-versus-decoy model NLL was
scored; relaxing the clash threshold after seeing this result would invalidate
the control.

Reproduce Cα audits with `rigid_pose_feasibility.py` and the committed exact
manifest and masked positions. The V5 JSON is the initial run with only the
first eligible candidate retained; the V6 JSON includes the eight-candidate
search required for the all-atom gate. The complete source script and audit
are committed rather than silently rewriting the failed controls.
