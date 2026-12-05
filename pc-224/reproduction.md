# Reproducing the finite-energy, low-spin pion rectangle

## Public verification

Use Python 3.12.14, python-flint 0.9.0 and SymPy 1.14.0. The run archived on 5 December 2026 used macOS 15.6 on arm64. From this directory run

```sh
python continuum.py --output replay-continuum.json
python test_full_unitarity.py
```

The first program reads the five exact rational coefficient files, certifies the D-wave targets in $\mathbb Q(\sqrt6)$, encloses the three S/P inputs, tests the five threshold inequalities and the Adler signs, and proves strict positivity of the five disk margins and three tail margins throughout $[16,100]$. Its complete energy partition has 199 closed cells with total width 84. The sign test in the second command uses direct angular interval integration at $s=5$ and establishes $\mathrm{Im}\,a_0^{(2)}<-0.07$ at each vertex. [Five models](family) · [Archived continuum output](continuum-verdict.json)

### Uniform angular enclosure

Write $r(z)=(d-\sqrt{4-z})/(d+\sqrt{4-z})$, $d=\sqrt{8/3}$. Above threshold take the upper rim. At $x=\cos\theta$, $t=(4-s)(1-x)/2$ and $u=(4-s)(1+x)/2$. Let $A_s=A(s,t,u)$, $A_t=A(t,s,u)$ and $A_u=A(u,t,s)$. The three isospin amplitudes are $3A_s+A_t+A_u$, $A_t-A_u$ and $A_t+A_u$. We use $a_\ell^I=\tfrac12\int_{-1}^1P_\ell(x)T^I\,dx$ and the absorptive remainders

$$\mathrm{Im}\,T^I(s,1,3-s)-\sum_{\ell\in L_I}(2\ell+1)P_\ell(1+2/(s-4))\,\mathrm{Im}\,a_\ell^I(s),$$

with $L_0=L_2=\{0,2\}$ and $L_1=\{1\}$. The five disk margins are $\mathrm{Im}\,a_\ell^I-\sqrt{1-4/s}\,|a_\ell^I|^2$.

Choose the Bernstein ellipse $x=(w+w^{-1})/2$ at $|w|=R=4/3$. On the closed ellipse $|x|\le25/24$. On the energy interval $\mathrm{Re}\,t,\mathrm{Re}\,u\le (100-4)(25/24-1)/2=2$. At the four subthreshold Adler endpoints the corresponding bound is $(4-.360)(1+25/24)/2<4$. Thus the principal square roots for the angular variables are analytic with positive real part, and $|r(t)|,|r(u)|\le1$. Also $|r(s)|\le1$ for each real energy considered. Each symmetrized monomial contains at most two terms, the largest absolute isospin multiplicity sum is five, and $|P_\ell(x)|<3$ for the listed spins. For coefficients $c_j$, $M=30\sum_j|c_j|$ bounds $|T^I P_\ell|$ on and inside the ellipse.

The Laurent expansion in $w$ and Cauchy's integral bound give Chebyshev coefficients of absolute value at most $2M R^{-k}$ for degrees $k\ge1$. Cutting the series at degree 127 gives a uniform tail at most $2M R^{-127}/(R-1)$. Both the true normalized integral and the positive normalized Gauss–Legendre sum have operator norm one and they agree on degree 127. Their difference for the full function is bounded by $4M R^{-127}/(R-1)$. This error is added to both components of every complex wave enclosure. The code uses certified nodes and weights and parity to pair the positive and negative nodes.

The energy check applies the same quadrature enclosure simultaneously to all real energies in each closed interval. It bisects exact rational endpoints until every lower margin exceeds $10^{-9}$. The sum of accepted widths is checked exactly. The threshold calculation expands the input monomials over $\mathbb Q(\sqrt6)$ and checks exact equalities for both D waves. [Public interval implementation](continuum.py)

## Rebuilding each search seed and rational amplitude

The recorded proposal environment also used NumPy 2.3.5, SciPy 1.18.1, CVXPY 1.9.4, Clarabel 0.11.1 and mpmath 1.3.0. These commands reproduce the five archived numerical seeds in that environment. They are given individually so each target, disk margin and tail tolerance is explicit.

```sh
python fit.py --degree 4 --additional --conjugate --d0 0.00175 --d2 0.00017 --margin 0.002 --tail 0.0002 --out replay/seeds/center
python fit.py --degree 4 --additional --conjugate --d0 0.00145 --d2 0.00011 --margin 0.002 --tail 0.0002 --out replay/seeds/0
python fit.py --degree 4 --additional --conjugate --d0 0.00145 --d2 0.00023 --margin 0.002 --tail 0.0002 --out replay/seeds/1
python fit.py --degree 4 --additional --conjugate --d0 0.00205 --d2 0.00011 --margin 0.002 --tail 0.0002 --out replay/seeds/2
python fit.py --degree 4 --additional --conjugate --d0 0.00205 --d2 0.00023 --margin 0.002 --tail 0.0002 --out replay/seeds/3
```

The search uses 41 equally spaced energies and 64 angular nodes. The optimizer uses Clarabel with `tol_gap_abs=1e-10`, `tol_feas=3e-11` and `max_iter=450`. Components above the absolute cutoff of $10^{-10}$ are serialized to 14 significant digits. The grid proposes candidates. The separate continuum verification supplies the proof.

```sh
python exact_threshold.py replay/seeds/center/amplitude.json --out replay/exact/center --d0 0.00175 --d2 0.00017
python exact_threshold.py replay/seeds/0/amplitude.json --out replay/exact/0 --d0 0.00145 --d2 0.00011
python exact_threshold.py replay/seeds/1/amplitude.json --out replay/exact/1 --d0 0.00145 --d2 0.00023
python exact_threshold.py replay/seeds/2/amplitude.json --out replay/exact/2 --d0 0.00205 --d2 0.00011
python exact_threshold.py replay/seeds/3/amplitude.json --out replay/exact/3 --d0 0.00205 --d2 0.00023
for model in center 0 1 2 3; do
  cmp "replay/seeds/$model/amplitude.json" "seeds/$model.json" || exit 1
  cmp "replay/exact/$model/rational.json" "family/$model/rational.json" || exit 1
  cmp "replay/exact/$model/amplitude.json" "family/$model/amplitude.json" || exit 1
done
```

All fifteen file comparisons succeeded on the stated platform. Runs on a different optimization stack can instead start directly from the archived rational models. [Replay digests and exact versions](search-replay.json)

## Optional original benchmark replay

Physics Commons acknowledged this issue for written review. The following computations are the submitter’s replays of OpenPhysics-Bench at revision `c8eaa2a1b604f4106a012d66f660644cbb6a8568`. An authorized reviewer can obtain the files at the pinned revision, retaining the verifier directory layout. [Pinned verifier, rules and reference](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000224/tests/verifier) · [Task statement at the same revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000224/environment/task)

SHA-256 fingerprints for the locally replayed inputs:

- `check.py` — `4bbfa0f1dedc1951be10ae1424d496fd7cbab88493de5500a32b6c8a5769f2a5`
- `records.json` — `47bfe5840e5729d6594205f3d89d798fb5e8e78db452c0eb6fd2b2559c0e202d`

Run from this material directory, setting `VERIFY` to the recovered `tests/verifier` directory. The final line gives the benchmark’s verdict for the submitted certificate or model.

```sh
python "$VERIFY/check.py" submission
```

For the five exact rational models run `python verify_family.py "$VERIFY/check.py"` with the dependencies in the README. The decimal benchmark output is archived as provenance. The scientific submission makes a restricted feasibility claim and does not use the normalized score as evidence of a new physical result. For an independent interval disproof of full partial-wave unitarity in these examples run `python test_full_unitarity.py`.
