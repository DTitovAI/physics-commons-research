# A two-sided bound for isotropic Einstein–Vlasov compactness

Let $C_*$ be the supremum of $2m(r)/r$ over positive radii and the regular continuous-profile equilibria of OpenPhysics-Bench Problem 86. We obtain

$$
0.494853008 < C_* \le \frac{1678661696761}{3392174000000} < 0.494863087 .
$$

The width of this enclosure is less than 0.000010079. The lower side comes from a specified, admissible microscopic distribution with a finite energy width and a positive tail. The upper side holds at all radii of all equilibria in the stated class. These conclusions concern static solutions in spherical symmetry with isotropic momenta.

The [upper-bound proof](proof.md) retains the pressure-to-density ratio as a variable in the comparison. Its two exact checks use different polynomial bases. The [explicit lower example](lower.md) encloses the original field equations for a regular distribution on 69 radial intervals.

## Reproduction

Run in this directory with Python 3.10 or newer. The first command uses only the standard library. The other two commands use SymPy 1.14.0 and python-flint 0.9.0, installable from PyPI. All numbers entering the sign checks are rational.

```sh
python3 verify_pressure.py
python3 independent.py
python3 verify_lower.py
```

[Recorded outputs](trace/replay.json) give both endpoint bounds, the upper-bound subdivision counts and the lower-bound interval counts. To regenerate the lower certificate using decimal series arithmetic, run the command below and compare the result byte for byte with mono-tube.json. Decimal arithmetic is used only to select coefficients. The lower verifier independently proves inequalities for the supplied rational coefficients.

```sh
python3 trace/build_tube.py 69 16 rebuilt-mono-tube.json
cmp mono-tube.json rebuilt-mono-tube.json
```

## Comparison and status

The Physics Commons benchmark describes an earlier kernel-verified proof of the half bound with the stronger constant 0.49963 in the continuous-profile class. Its comparison uses a kinetic moment estimate and a differential barrier. The present construction uses that public mathematical starting point and introduces an explicit comparison boundary depending on pressure, together with an admissible example close to it. The new constants have a written computer-assisted proof. The official program returned zero at input validation because this is a written package without submission.json and Solution.lean. It did not check a theorem in Lean. [Recorded official output](check_output.txt). [OpenPhysics-Bench Problem 86](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-einstein-vlasov-buchdahl) · [D38](https://openrsi.foundation/openrsi-physics/#D38)

Two prior community solutions for related problem PC-25 give quantitative comparisons. Evan Schöpke's proof states 0.498647. Jing-Hong Han's written endpoint is 5106297/10250000, approximately 0.498175317. Their PC-25 setting also treats measurable profiles. We claim the two-sided interval for the class of Problem 86. The precise optimum and its possible attainment remain open in our analysis. [Schöpke, issue 132](https://github.com/OpenRSI-Foundation/physics-commons/issues/132) · [Schöpke's written endpoint](https://github.com/gaiapunk/ATUF-Public/blob/308195d52be55764feeacd4b3cdb4c16c7231f67/research/openrsi/pc-25/proof.md) · [Han, issue 144](https://github.com/OpenRSI-Foundation/physics-commons/issues/144)

This is a mathematical follow-up prepared after the benchmark's 27 November 2026 literature cutoff. We do not seek credit as a cutoff-compliant blind benchmark run. The 100-point milestone requires a complete Lean proof of the one-half bound. The quantitative interval and the near-extremal example here are submitted for mathematical assessment.

## Sources

- Gerhard Rein, *Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas*. The moment formulas, the static field equations, the existence theorem for our example and the compactness question appear in Sections 3 and 8. [Review](https://arxiv.org/html/2305.02098v1)
- OpenRSI Foundation, *OpenPhysics-Bench* (2026), Problem 86 and discovery D38. The public summary supplies the earlier quantitative bound and kinetic inequality. We checked the task interface and physical hypotheses using the released problem package. [Problem and terms](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-einstein-vlasov-buchdahl) · [Website](https://openrsi.foundation/openrsi-physics/#task-frontier-einstein-vlasov-buchdahl)
- The two related PC-25 community proofs and their dates are identified in the comparison above. The research log records when they were consulted.

Denis Titov (Independent researcher, DTitovAI), with OpenAI Codex assistance.
