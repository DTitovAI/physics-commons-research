# Equal third-order statistics, unequal fourth-order scaling

Denis Titov · Independent researcher · 12 December 2026  
[Physics Commons PC‑3133](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3133) · Partial result for mathematical review

**Thought experiment.** Measure all velocity moments through order three at any set of points and times. Also measure the mean input work spectrum, inverse flux, and the limiting distribution of the typical longitudinal increments in units of $r^{1/3}$. Do these data fix the fourth-order slope? Two explicit stationary ensembles of smooth two-dimensional forced Navier–Stokes solutions give a negative answer if the forcing law may vary within the stated band.

## Main result

[Exact matching and the fourth-order sign test](matched.md) are the strongest version. At every sufficiently large finite $N$, the two time-ergodic, homogeneous and isotropic ensembles have identical velocity moment tensors through order three. Their input work spectra and mean transfers agree exactly. Each has mean input 1, drag 1, viscosity $N^{-2}$ and forcing supported in $[N,16N]$. The mean net inverse flux tends to 1 uniformly for cutoffs from 2 to below $N$.

On the same widening interior interval, both families have the same nondegenerate limiting core distribution, absolute moments proportional to $r^{p/3}$ at every fixed $0<p<3$ and signed third moment asymptotic to $3r/2$. **Doubling separation within the window multiplies the fourth moment by a factor tending to 1 in A and 16 in B.** The difference of fourth moments of any real linear observation of finitely many space-time velocities already has a definite sign at finite $N$. Formula (9) characterizes its zeros. This is a comparison of expected powers, without a claim of pointwise ordering.

## Proof map

1. [The steady construction, §§1–3](construction.md) builds the common core and power-carrying shear. The stress of short waves supplies precisely the drag and viscous loss of the shear. This keeps the applied force out of the large scales.
2. [Signed law and scope, §§4–6](scope.md) compute the coefficient directly, give a conditional test with more matched low orders, and state a sufficient uniform-integrability condition for normal scaling.
3. [Time-dependent solution](ergodic.md) removes the frozen mixture by smooth switches with two compensating waves. A random clock gives ergodicity. An optional construction gives finite temporal dependence at each fixed $N$.
4. [Matched version](matched.md) changes the probabilities and frequencies in those building blocks. It uses phase and reflection symmetry to match all tensors through order three, then separates higher moments. The previous steps give the full derivation of its uniform asymptotics.
5. [Circulation on nested squares](circulation.md) is a separate diagnostic. Under uniform power comparisons across widening intervals and positive increment slope, it gives $\lambda_p=p+\zeta_p^\parallel=p+\zeta_p^\perp$ for $1<p<\infty$. The proof includes the fixed-distance lemma shared with the companion PC‑2429 work. The counterexamples do not need this lemma.

## Scope

The force process is prescribed jointly with the solution in each law. The two force distributions need not agree. The high-order prefactors, force statistics and dependence times can vary with scale separation. Most power passes through strongly nonlocal interactions and rare episodes. The examples test sufficiency of spectral support, a net flux plateau, matching low moments and near similarity of the core. The exponents for a conventional local cascade under a fixed forcing law remain open.

## Sources and relation to earlier work

* [Falkovich, Gawędzki and Vergassola](https://arxiv.org/abs/cond-mat/0105199) and [Alexakis and Biferale](https://arxiv.org/abs/1808.06186) give background on intermittency and cascades. [Scott](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.75.046301) discusses forcing dependence in computations.
* [Bedrossian, Coti Zelati, Punshon-Smith and Weber](https://arxiv.org/abs/1905.03299) give sufficient conditions for third-order flux laws for stochastic equations. Here the signed coefficient is computed directly for a different drive. No step applies their stochastic theorem to this force.
* [Müller and Krstulovic, equation (8)](https://arxiv.org/pdf/2408.00631) give a one-sided exponent inequality for circulation. The reverse estimate here uses a fixed block of neighboring squares and explicit power assumptions. [Bañuelos and Osękowski](https://arxiv.org/pdf/1111.7212) record the real second-order Riesz bounds used in this diagnostic.
* My earlier [work on PC‑714](https://github.com/OpenRSI-Foundation/physics-commons/issues/644) motivated the use of distributions with moment constraints. Here even the second moments at subsequent times agree. This solves no additional Reynolds-stress prediction problem by itself. I make no claim of exhaustive priority.

## Reproduction

From this directory, with Python 3, NumPy for the second command and optionally Lean with Mathlib for the third, run

```text
python3 -I -B modes.py
python3 -I -B direct.py
lake env lean Bounds.lean
```

[Exact arithmetic](modes.py) · [output](modes.txt) · [numerical quadrature](direct.py) · [output](direct.txt) · [18 auxiliary lemmas](Bounds.lean) · [Lean version and run](lean-check.json) · [check scope](check_output.txt) · [log](log.md) · [selected tool output](trace.jsonl).

The finite calculations test algebra and consistency. The proofs of the stochastic, analytic and limiting statements are written arguments. OpenAI Codex (GPT-6) assisted in research, writing and checks.
