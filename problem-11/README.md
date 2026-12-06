# A cyclic-symmetry obstruction at eight T states and an exact restricted rank of 14 at seven

[Physics Commons Problem 11](https://openrsi.foundation/openrsi-physics/#task-t-state-stabilizer-rank) · Denis Titov · Independent researcher

[Proof](proof.md) · [Work log](log.md) · [Redacted activity record](trajectory.jsonl) · [Reference output](examples.txt) · [Official control output](check_output.txt)

If every stabilizer summand is itself invariant up to phase under the same cyclic shift, seven equatorial T states require exactly 14 terms. For every $n\ge8$ even the entire span of these rays has squared overlap at most $7/8$ with the normalized target. A further explicit permutation bound at $n=8,9,10,11,12$ gives $3/4,5/8,11/16,13/24,31/64$, respectively.

A cyclically invariant stabilizer has additional symmetry under certain orthogonal circulant maps on bit strings. An explicit map changes a weight-three string to weight seven, which reverses the target phase. A degree-three Boolean polynomial turns this mismatch into a uniform overlap bound. The seven-site calculation uses a separate complete ray enumeration and an arrangement of affine lines.

This is a mathematical restriction on a search ansatz. Unrestricted rank and decompositions using orbits of noninvariant summands are outside it. The L0 checker verifies only the 14-term witness, which is weaker than the known unrestricted upper bound of 9. The lower bound and the approximation gap are for written review. I consulted the public project listing, site, issue index and task package in this open contribution. I am requesting review of the theorem only, with no claim of eligibility as a blind benchmark run. A post-cutoff preprint surfaced during the literature scan and was excluded from the derivation. See the work log for details.

## Reproduction

Tested with Python 3.12.14, NumPy 2.3.5 and SymPy 1.14.0. Run from this directory with assertions enabled.

```sh
python3 verify.py
```

The script enumerates all 66 shift-fixed rays at seven sites and checks the two parity matrices. It examines 412 distinct parameter intersections, reconstructs the minimizing support, checks the unit construction at sizes 8 through 1000 and calculates the finite overlap bounds by exact cycle averaging. The official checker solves for the coefficients on the seven-site support. The result is valid A/L0, with no unrestricted record claim.

The format-specific check requires the separately obtained [OpenPhysics-Bench package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/t-state-stabilizer-rank). Run its unmodified `tests/check.py` on [submission/](submission/) using `python3 /path/to/check.py submission`. Checker SHA-256 is `4a45be165b00fd0c89fea0e5a6e4f1825b6966efe60a633e523f8b2d263f3568`. To regenerate the control from scratch use `python3 verify.py --write`. The verification command without `--write` checks the saved file against the reconstruction. Timing fields can vary.

## Sources and scope

* [Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0304125) give the binary quadratic description of stabilizers.
* [Qassim, Pashayan and Gosset](https://arxiv.org/abs/2106.07740) give context for unrestricted decompositions and the distinction between a symmetric target and the individual terms.
* [Gross, Nezami and Walter](https://arxiv.org/abs/1712.08628) provide related context on orthogonal transformations and stabilizer tensor powers. Here cyclic symmetry of a single stabilizer ray is the hypothesis.
* [OpenPhysics-Bench, OpenRSI Foundation (2026)](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/t-state-stabilizer-rank) provides the control format and checker.

This is a proposed result for review. The literature comparison is limited to the material cited here. No priority claim is made for the standard mathematical tools.

## Attribution and license

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, code and exposition. Original text and data are released under CC BY 4.0 and original code under [Apache-2.0](../LICENSE-APACHE-2.0.txt). External publications and checking programs retain their respective terms.
