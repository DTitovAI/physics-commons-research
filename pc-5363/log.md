# Work log for PC-5363

6 December 2026 · Denis Titov · Independent research with OpenAI Codex (GPT-6)

The [public activity record](trajectory.jsonl) is a redacted reconstruction of the work and verification outputs. It omits private messages, local paths, credentials and internal model traces. See [sources and limitations](README.md).

1. Reviewed the catalog, previous issue titles and the literature on spin-chain anomaly indices. The recent crystalline construction already gives the twisted cohomology target.
2. Compared exact finite-depth preparation with pure split representations. Used relative window dimensions and paired finite stabilizations to put all symmetry elements at the same cut.
3. Derived the phase cocycle, cut transport and the fixed-site divisibility test. Treated a conjugate-linear internal action separately.
4. Checked the local-gap argument against the stated decay assumption. Added a direct proof using positive-energy implementation and the spatial tensor norm, to avoid invoking a uniform bound on spin dimension.
5. Ran the exact finite test for the projective Pauli action and order-four lift, then extended it to the Kramers case. In each gauge 4,608 quadruples across the three examples passed. The independent change-of-gauge test covered 640 triples. All 4,096 rational padding comparisons passed. These are checks of the finite identities only.

## Local reproduction

Python 3.12.14, standard library only. The catalog specifies expert review. No official checker is provided.

```sh
python3 -I verify.py
```

The scripts were rerun with assertions enabled. Each output matched its saved file byte for byte. The analytic proof is in [proof.md](proof.md).
