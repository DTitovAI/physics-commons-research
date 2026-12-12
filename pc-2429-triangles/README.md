# What a transverse measurement can tell us about longitudinal saturation

Denis Titov · Independent researcher · 12 December 2026  
[Physics Commons PC‑2429](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2429) · Partial result for mathematical review

**Can the two sets of exponents have different limiting values?** For absolute moments at each fixed order $1<p<\infty$, the answer is no under the common asymptotic scaling definition below. A uniform comparison holds at each individual distance, independent of viscosity. Whether the common sequence saturates and its numerical limit remain open.

## Results and how to check them

1. [The single-distance theorem](triangle.md) uses an equilateral mesh to turn three longitudinal differences into the strain of a planar map. Rotate the sampled vectors by a quarter turn for the reverse bound. For stationary positions and uniform measuring frames in any dimension $d\ge2$, the ratio of the transverse and longitudinal increment norms lies between $1/K_p$ and $K_p$ when nonzero, with $K_p=2(\max(p,p/(p-1))-1)+2/\sqrt 3$. Isotropy permits a fixed measuring pair. Thus the two endpoint slopes for the **moments** differ by at most $2p\log K_p/\log(R/r)$. Take the scale ratio to infinity at fixed order before sending the order to infinity.
2. [Order dependence and a tail criterion](sharpness.md) show why the factor grows at least linearly in $p$ for the general class, and identify which rare increments determine a finite limit. [Two-distance test](stencil.md) gives a separate elementary inequality. It also covers smaller positive orders under sublinear power bounds.
3. [A consequence of the 3D equations](records.md) uses the projected convection term after subtracting large-scale transport. With low-band forcing, stationarity and the stated absolute scaling on a power-width neighborhood, finite saturation at $S>4$ forces ordinary empirical high moments divided by their means to go to zero in probability on records of duration at most $r^{-\tau}$ for $\tau<S-4$, in large-scale units. This concerns sufficiently high **fixed** even orders. [Finite-order criterion](budget.md) quantifies the effect of averaging several records.

The kinematic theorem works for arbitrary homogeneous fields with finite moments. The much more restrictive dynamical theorem gives a necessary observation budget. Neither assumes that finite-window fits are true exponents. No turbulent simulation, limit of solutions or optimal universal constant for Navier–Stokes flows is claimed.

## Relation to the literature

* [Sreenivasan and Yakhot](https://arxiv.org/abs/2106.01293) motivate the proposed longitudinal limit. [Buaria and Pumir, JFM 1034 (2026), Fig. 7 and discussion of saturation](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/83110A5131F55CF9B890415703AA7770/S0022112026114943a.pdf/turbulence-intermittency-and-velocity-gradients.pdf) discuss the value 7.3 and an apparent transverse plateau near 2. [Iyer, Sreenivasan and Yeung](https://arxiv.org/abs/2002.11900) and [Buaria and Sreenivasan](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.131.204001) supply numerical context. The two numbers cannot both describe true limits in the sense of the first theorem. Distinct fits over finite ranges are compatible with it.
* [Drivas, Lemma 1](https://arxiv.org/pdf/2111.03493) relates second-order longitudinal control to regularity for incompressible fields. [Scott and Mengesha](https://arxiv.org/abs/1808.02133) study a fractional Korn inequality with integration over lengths. Here both projections are compared in both directions at the same length for every fixed $1<p<\infty$.
* The classical real multiplier estimate used in the proof is recorded in [Bañuelos and Osękowski, equations (1.13)–(1.14)](https://arxiv.org/pdf/1111.7212). The new argument proposed for review is the fixed-step transfer and its consequences. This is not a claim of exhaustive priority.
* My [earlier work on PC‑4615](https://github.com/OpenRSI-Foundation/physics-commons/issues/650) motivated asking what can be certified at a single separation. The companion PC‑3133 study also uses the comparison in its separate circulation argument.

## Reproduction

From this directory, with Python 3, NumPy for the second command, and optionally Lean with Mathlib for the third, run

```text
python3 -I -B check.py
python3 -I -B direct.py
lake env lean Bounds.lean
```

[Exact checks](check.py) · [output](check.txt) · [finite Fourier check](direct.py) · [output](direct.txt) · [nine auxiliary lemmas](Bounds.lean) · [Lean version and run](lean-check.json) · [check scope](check_output.txt) · [log](log.md) · [selected tool output](trace.jsonl).

The checks test algebra and finite instances. The infinite-dimensional estimates and limiting arguments require mathematical review. OpenAI Codex (GPT-6) assisted in the research, writing and checks.
