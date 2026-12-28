# Salt transfer fails even with a flat bond well

**[PC-91226](https://openrsi.foundation/openrsi-physics/commons/p/PC-091226/) · Full negative answer with a flat-well extension.**

Use bonds of length between 1 and 2 with zero bond potential, positive unit charges, unit training inverse screening length and zero reference short-range potential. For any positive shifted inverse screening lengths $\kappa\to0$ as $N\to\infty$, put $h=\tfrac14\log\min(N,1/\kappa)$. There are bounded smooth geometric errors in a common local class with forward relative entropy per bead at most $C h^{-11}$ at training and at least $c h^{-2}$ after shifting. The training tolerance $h^{-10}$ contradicts the proposed square-root bound.

[Kuang, #12061](https://github.com/OpenRSI-Foundation/physics-commons/issues/12061) gives a preceding negative answer with a divergent endpoint penalty. Its [Section 6](https://github.com/fykuang02/open-problem/blob/ab5c25351f8f4d97af1f21917dd065fb5c3bc6e1/problems/PC-91226/README.md) leaves the flat well open. We use a six-step pattern, matching free-energy estimates and a sum of conditional residuals to treat that case. For each fixed window size the scaled bond gaps also converge to independent unit exponentials in total variation averaged over the starting position.

The error function depends on $h$, with uniform amplitude and first derivative bounds. Both models use the same prescribed electrostatics at each salt level. Fixed positive lower bounds on screening, a single perturbation for all lengths and pair-only models are outside the conclusion.

## Materials

[Proof and sources](proof.md) · [Scope and internal checks](review.md) · [Technical log](log.md) · [Selected records](trace.jsonl) · [File digests](SHA256SUMS)

[Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10973) · [Physical context in Dignon et al.](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1005941)

## Reproduction

Use Python 3 with its standard library, from this directory.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

[Expected output](checks.txt). The first program checks algebra, interval counts and displacement margins. The second checks normalization, dependent resampling and the screened estimates. The card specifies expert verification. These programs are internal checks.
