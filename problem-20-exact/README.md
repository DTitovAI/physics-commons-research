# Exact sharp margins for permanental dominance of five planar vectors

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex. 5 December 2026.

For three subgroup functions on real positive semidefinite matrices of order five and rank at most two, the optimal constants in the normalized permanental-dominance inequality are the smallest real roots of three explicit irreducible polynomials of degree six.

- $C_5$ with its trivial character has sharp constant $6.548322786364281\ldots$.
- $D_5$ with its trivial character has sharp constant $5.572529457880564\ldots$.
- The affine group of order 20 with its quadratic character has sharp constant $4.835665690980752\ldots$.

In each case all attaining configurations are determined. A normalized configuration within $\epsilon\le 0.00002$ of optimal can be aligned and relabeled so that the norm of its four angular errors is at most $\sqrt{\epsilon}$ radians. A separate proof gives a single orbit of minimizers throughout the real parameter range $0<k\le1$ interpolating these three cases. [The theorem, the sextics and the proof](proof.md) · [Exact output](verification.json)

Yohtaro Soga previously certified numerical intervals of width below $2.8\times10^{-8}$ and explicitly left the exact optima open. The new claims determine the algebraic values, prove attainment and classify equality. The paper by Lieb and the subsequent rank-two and order-five work concern the broader dominance inequality. The scope of the sharp constants here is real planar Gram matrices. [Prior intervals and sources](https://github.com/OpenRSI-Foundation/physics-commons/issues/147) · [Lieb](https://www.jstor.org/stable/24901474) · [Wanless survey](https://arxiv.org/abs/2202.01867) · [Real rank-two result](https://github.com/blueberryvertigo/permanent-on-top-rank-two) · [Order-five preprint](https://hexagonmath.org/2611.01248v1)

## Reproduction

Run the following in this directory with Python 3 and SymPy (tested with 1.14.0). The global bounds and the interpolation across all parameters use Python's standard library. SymPy supplies rational polynomial elimination and real-root isolation. The complete run compares the regenerated checks with the archived output.

~~~sh
python -B replay.py
~~~

The optional numerical search can be reproduced using NumPy and SciPy. Its witness search starts from a fixed random seed. All inputs to the exact proof are explicit and can be checked independently of this search. [Search](search.py) · [Rational geometry verifier](verify.py) · [Independent harmonic formulas](fourier_audit.py) · [Polynomial derivation](algebra.py) · [Uniform parameter proof](family.py)

## The project's six-target check

The original verifier gives **A, L4, 100/100** for the six rational certificate margins $3/2,6,5,15/2,25/4,4$ in benchmark order. The checker accepts rational positive semidefinite Gram certificates in a prescribed basis. The three irrational sharp optima and the classification are verified by the separate open programs above. Benchmark Problem 20 appears in the full task index. The Commons intake reported that Problem 20 was outside its submission list. This is an independent public mathematical follow-up to the existing discussion. [Benchmark index](https://openrsi.foundation/openrsi-physics/data/tasks.json) · [Intake discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/147) · [Official verdict](check_output.txt) · [Certificate](submission/proof.json)

With a separately obtained original checker, the same command also replays the official verdict. Its expected SHA-256 is 9fed5beab6180671a4eeb438227c2d927bcbb136d6572839f7c144aea6d6c24e.

~~~sh
python -B replay.py --official /path/to/task/tests/check.py
~~~

To reconstruct the rational benchmark certificate from its group targets, use NumPy and CVXOPT (tested with 1.3.2) for the first command. The final sharp squares for the three rational cases use only integer and rational arithmetic.

~~~sh
python baseline.py /path/to/task/environment/task/files/sos_target.py /tmp/permanent-baseline
python build_standard.py /tmp/permanent-baseline/proof.json /tmp/permanent-sharp
python -I /path/to/task/tests/check.py /tmp/permanent-sharp
~~~

The search was informed of the open question by the December 3 public issue after the benchmark's November 6 source freeze. The construction started from the group definitions and random search. The earlier author's witness files, certificate data, implementation and trajectories were not used. This is open follow-up research, with the benchmark score supplied solely for reproducibility. [Work log](log.md) · [Redacted activity record](trajectory.jsonl)

Original code is licensed under Apache-2.0. Original text and certificate data are licensed under CC BY 4.0.
