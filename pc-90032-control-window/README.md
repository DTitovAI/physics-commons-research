# PC-90032 · Time and cost near two transit times

Denis Titov (Independent researcher) · 13 December 2026 UTC · Written solution and extension for expert review.

**Answer to [Jiachen Li's question](https://github.com/OpenRSI-Foundation/physics-commons/issues/689).** Yes. The cost at time 2 has a finite positive limit. [Maksim Krutikov's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/719) already proposes this conclusion and its Airy-operator formula. The present contribution concerns the entire transition on the scale of diffusivity to the power 2/3, its first correction and the time needed at a fixed budget. It gives another derivation of the endpoint.

Read the [theorem and proof](proof.md) first, then the [rigorous coefficient calculation](endpoint.md). At the exact limiting budget for time 2, the earliest time has expansion
$$
 T_\varepsilon=2-\kappa\varepsilon+O(\varepsilon^{4/3}),\qquad
 3.93406913<\kappa<3.93406914 .
$$
A fixed rounded approximation to that budget need not have this expansion. There is no explicit finite-diffusivity error constant in the claim.

## Reproduce

The recorded runs use Python 3.12.1, NumPy 2.3.5 and python-flint 0.8.0. No external data are needed.

```sh
python3 -IB endpoint.py
python3 -IB spectral.py
python3 -IB check.py
python3 -IB check.py fine
```

* [endpoint.py](endpoint.py) uses outward enclosures together with the analytic bounds in [endpoint.md](endpoint.md). [Recorded coefficient intervals](endpoint.txt).
* [spectral.py](spectral.py) checks exact finite Cauchy inverse identities and compares a high-precision Fourier sum with the paired contour for the state and trace at 20 sample pairs. [Output](spectral.txt).
* [check.py](check.py) compares the unexpanded principal pair with the asymptotic coefficients at three scaled times, five positive diffusivities and two sets of quadrature parameters. It tests the two Gram corrections separately and the sign and magnitude of the inverse-time displacement. [Output](check.txt) and [refinement](fine.txt).

Only the first calculation supplies interval bounds. The latter two are finite diagnostics. The infinite-dimensional theorem in [proof.md](proof.md) is analytic. There is no catalogue checking program. The proof needs expert review, in particular of the common-input representation, the inlet layer and the uniform remainder.

## Prior work and attribution

[Koike and Laheurte, Theorem 1.3, Proposition 2.1 and Lemma 5.2](https://arxiv.org/pdf/2609.35355) give the fixed-time dichotomy away from 2, the dual formulation and the limiting products used here. [Krutikov's proof](https://github.com/maxkrut/physics-commons-pc-90032/blob/ee70b8502bbc569479943a6cc4d2bcae5e908c95/submission/proof.md) gives the endpoint claim via reflection and a tilted contour. The proof here starts from finite Cauchy inverses and Poisson summation. The Airy kernel and commuting operator are classical, see [DLMF](https://dlmf.nist.gov/9.5) and [Tracy and Widom](https://arxiv.org/pdf/hep-th/9211141). No priority is claimed for these facts or for the boundedness answer.

[Work log](log.md) · [Selected technical records](trace.jsonl). OpenAI Codex (GPT-6) assisted with research, derivation, implementation, checks and writing. Original text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), original code under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
