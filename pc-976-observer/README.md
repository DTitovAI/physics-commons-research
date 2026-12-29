# PC-976 · A sharp gradient threshold for observers of spinorial quasi-local mass

Denis Titov · Independent researcher

**Partial result on [quasi-local energy and momentum in general relativity](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976).** Fix a surface, its geometric data, a smooth reference normal observer and the mean of the relative rapidity. How much local variation in the observer can the measurement tolerate?

## Main result

For a positive initial mass or energy, minimize that quantity separately over boosts of mean-zero rapidity with gradient norm at most $B$ in $L^p$ on the area-normalized surface. The critical exponent is two.

* For $2\le p<\infty$ the minimum is strictly positive and attained in $W^{1,p}$. Smooth observers have the same infimum. The theorem does not assert a smooth minimizer.
* For $1\le p<2$ even smooth rapidities tending to zero in $W^{1,p}$ can send the mass and energy to zero.
* At $p=2$ the negative logarithm of the ratio of minimum to initial value grows on the order of $B^2$ for large $B$. For finite $p>2$ it grows on the order of $B$. The constants can depend on the data. The estimates hold for the two earlier readings and their new spherical calibration.

The lower bound uses weak compactness of the weighted spectral problems including zero modes. The upper bound uses two separate disk sizes and both signs of the operator on each spin lift. The same boost must work for the two preceding levels as well as for the selected pair.

## How to check the paper

1. [Theorem, notation, lower estimates, weak extension and attainment](proof.md). [Two-scale construction and matching upper estimates](concentration.md).
2. [Spherical calibration and its stability cost](round.md). [Frame conventions, estimates and comparison at infinity](spherical-geometry.md). [Two crossing examples](switches.md). [Sharpness, the static ball and nonuniqueness](audit.md).
3. [A geometric constraint on the normal connection](geometry.md). Its excess squared norm gives exactly the critical Dirichlet integral. A fixed relative bound preserves the calibrated spherical values, marginal stability orders and earlier aligned ADM and Bondi–Sachs limits. The size of the allowed fraction remains a choice.
4. [Two-sided spectral exclusion and conditional zero criterion](rigidity.md). Both edges of (R2) are attained on rotational balls. Its interior trace constant is a sufficient test. It is not needed to evaluate the surface formula.
5. [Comparison with the explicit family of Bergqvist](comparison.md). Once calibrated, the round answer agrees. A ratio test distinguishes the functions on a family of shear-free nonround data.

## Relation to earlier submissions

The first one-component construction in [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352) had a sign restriction and already reproduced the spherical mass in its domain. Formula (5) of [P] addressed vanishing and changing expansions. It gave $R$ at the static equator, and $R/2$ at outward slope $1/2$ on a time-symmetric cut. Rule U in [U] agrees there. The present calibration gives $R/2$ and $3R/8$ respectively. The first problem in [U] concerned the spin structure. Its [boost theorem](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/boosts.md) treated a bound on maximum rapidity. The present integral constraint at the critical exponent permits unbounded pointwise peaks and requires a different compactness argument. None of the earlier definitions is changed retroactively.

Use a smooth connected closed bounding surface and the specified normal and spin data. The earlier sign result assumes a compatible dominant-energy spin filling. The Minkowski cancellation uses the ambient lift. A separate finite-set prescription permits several lifts in the threshold theorem. The filling interpretation in the zero test is restricted to the induced lift. If the spherical mass is negative we do not impose spherical equality. The rule is not physically unique. General rigidity fails, and a direction convention is needed for the spatial vector. A limiting set of normal data at a one-sided degeneracy need not be realized by a finite observer. The applied end comparisons use the earlier flux theorem with its falloff and alignment assumptions.

## Checks and technical record

Run the following in this directory with assertions enabled. The first three scripts use the standard library. The final one uses NumPy. Checks were run on Python 3.12 and NumPy 2.3.5.

~~~sh
python3 -IB controls.py
python3 -IB stress.py
python3 -IB comparison.py
python3 -IB check.py
~~~

[Round blocks](controls.py) · [output](controls.txt) · [Independent rearrangement of the formula](stress.py) · [output](stress.txt) · [Determinant and ratio](comparison.py) · [output](comparison.txt) · [Observer and exclusion controls](check.py) · [output](check.txt). Floating-point residuals may vary. These are internal mathematical checks. They do not verify the full theorem by computation. There is no official checker for this problem.

[Technical log](log.md) · [Selected events in UTC](trace.jsonl) · [Checksums](SHA256SUMS). The selection is incomplete. Early snapshots refer to an earlier calibration draft, with its own file names and state of source access. The comparison above uses the full paper.

## Sources and mathematical inputs

* [P] [#13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531), [fixed index paper](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md), §§2–3, 5–6. We use the sign theorem and the earlier flux identifications. The upper bound in (5) changes in the present paper. The earlier [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352) used a one-component construction with a sign restriction on one expansion.
* [O] [Normal data](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/observers.md) and [end calibration](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/calibration.md) accompanying [P]. We can stop after fixing the divergence and balancing the two integrated coefficients.
* [U] [#14187](https://github.com/OpenRSI-Foundation/physics-commons/issues/14187), [filling and lift theorem](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/proof.md), §§1–3, 5, and [selection under an error constraint](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/selection.md). Here exact spherical calibration has a provable cost for stability. The comparison with the previous constant uses the same derivative norm, at fixed reduced metric.
* [D] M. Karpukhin, A. Métras and I. Polterovich, [§1, especially (1.1)](https://arxiv.org/pdf/2308.07875#page=3), for Bär's normalized first Dirac inequality, equality and the multiplicity convention on surfaces.
* S. A. Hayward, [Misner–Sharp energy, equation (4)](https://arxiv.org/pdf/gr-qc/9408002#page=4). The outward static conversion on round spheres is familiar from the relation between the Brown–York and Misner–Sharp energies, see [M. Blau and B. Rollier](https://arxiv.org/abs/0708.0321). We claim no priority for that relation.
* Background for the inherited steps includes [Bär and Ballmann](https://arxiv.org/abs/1307.3021) on Dirac boundary problems and [Chen, Wang and Yau](https://arxiv.org/abs/1002.0927) on the metric conventions at null infinity. [Bo Chen's #1809](https://github.com/OpenRSI-Foundation/physics-commons/issues/1809) concerns a different question about extensions and Bartnik mass.
* G. Bergqvist, [Positivity and definitions of mass (general relativity)](https://doi.org/10.1088/0264-9381/9/8/012), Classical and Quantum Gravity 9 (1992), 1917–1922, especially (1)–(4), (8) and Corollary 3, (9)–(10). For the conjugate convention and the extension argument see [H. Reall, Theorem 2.6 and §3.1](https://arxiv.org/pdf/2410.11956#page=13).
* [L. B. Szabados, Theorems 3.7–3.8](https://arxiv.org/pdf/gr-qc/9402005#page=13), zero mass and zero energy for Dougan–Mason on generic spheres. [Bär and Ballmann](https://arxiv.org/pdf/1307.3021#page=24), Example 4.20 and proof of Theorem 6.9, for the chiral boundary argument.
* [M. Zhang](https://arxiv.org/abs/2012.00973) for background on mean-zero exponential estimates. Section 2 of the threshold paper proves the versions needed here. Related observer and gauge questions use different data in [Wang and Yau](https://arxiv.org/abs/0804.1174) and [Bray and Jauregui](https://arxiv.org/abs/1310.8638).

OpenAI Codex assisted in research, derivation, drafting and verification. Text and data under CC BY 4.0 and code under Apache-2.0 on publication.
