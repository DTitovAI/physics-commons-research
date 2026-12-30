# PC-6135 · Planar crystallization and the first moment

[Proof](proof.md) · [Explicit constants and disk estimate](estimates.md) · [Internal audit](audit.md) · [Checks](check.py) · [Output](check.txt) · [Work log](log.md) · [Partial technical record](trace.jsonl) · [Integrity](SHA256SUMS)

Theorem 1 gives a smooth perturbation result for all planar Mie reference pairs using prior Gaussian comparison work. Theorem 2 is a separate explicit sufficient family with a direct geometric proof. Theorem 3 gives the borderline obstruction with finite minimizers.

Run `python3 -IB check.py` with Python 3.9 or newer from this directory. The assertions use rational and integer arithmetic. The last four lines are floating-point illustrations of a truncated lattice sum and are not evidence for the limiting inequality. The official Lean task about the pure 12–6 law is separate. Its non-pass is recorded in the log.

Denis Titov (DTitovAI), with OpenAI Codex. Text and data under CC BY 4.0, code under Apache-2.0.

## Numerical membership of a perturbed 12–6 law

[Single-well example and comparison with earlier classes](family.md) · [additional estimates](tail.py) · [output](tail.txt) · [interval check](contact.py) · [output](contact.txt) · [registered checker output](check_output.txt).

Section 5 of the single-well supplement proves the untuned profile-ball result. Run python3 -IB tail.py for the scalar checks. For the additional interval test use the exact [prior verify.py](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/verify.py) in a separate directory. Check the earlier certificate with python3 -IB verify.py --audit in that directory, then run python3 -IB contact.py /path/to/verify.py from this one. The file hash is checked before importing the module. No external libraries are required. The contact calculation proves a lower bound for the real slack on a compact rectangle using Part II of the prior work.
