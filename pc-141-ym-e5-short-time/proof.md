# Energy thresholds from short-time stress data

**PC-141 · YM-E5 · Partial result**  
Denis Titov · Independent researcher

## Scope

This note asks how much a short interval of local Euclidean stress correlations can say about the spectral threshold in the conditional continuum route to [YM-E5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E5/). The main quantitative result is the sharp leading cost of suppression for nonnegative spectral responses with a fixed error budget. A second result exhibits exact ambiguity of finite data even for canonical stress tensors acting as local translation generators. All estimates refer to one fixed law unless two distinct models are explicitly compared.

For the field-theory implication, assume the physical phase, its full nontrivial vacuum space, the stress assumptions, the shell representation and the prior comparison in [Part 1, §1](1-edge.md). In particular, write $m$ for the full Hamiltonian gap and $D$ for the observed energy edge. We use $m\le D\le 2m$ as an input. In this paragraph a zero gap is allowed. For the two-component observable the edge is exactly the spin-two edge. For the shear observable alone one uses its own edge, which also satisfies the comparison. Neither the construction of the required Yang–Mills phase nor a strict positive lower bound in that phase is proved here.

## Results and proofs

**A. Exact short-time data.** Let $F(t)=\int_D^\infty e^{-tE}w(E)\,dE$ where $w$ satisfies the lower and upper bounds in [Part 1, equation (3)](1-edge.md). Both of the local stress readings above give such laws. For distinct times $t_1,\ldots,t_n$ on one side of a reflection plane in any positive compact interval, minimize the quadratic form with entries $F(t_i+t_j)$ subject to the coefficients summing to one. If $R_n$ is its minimum and $R_*>0$ is a fixed reference in the same units, then
$$
 \lim_{n\to\infty}\frac{-\log(R_n/R_*)}{4\sqrt{2\sum_i t_i}}=\sqrt D .
$$
The arrays need no nesting or minimum spacing. [Part 1, §§2–4](1-edge.md) proves this by evaluating the projection kernel outside a flat half-line and comparing the densities.

**B. One prescribed sum.** With $t,h,d>0$ fixed, write $T_n$ for the Chebyshev polynomial of the first kind. Use the polynomial coefficients and total separations
$$
 T_n(2x-1)^2=\sum_{j=0}^{2n} b_{nj}x^j,\qquad
 Q_n(d)=\sum_{j=0}^{2n} b_{nj}e^{dhj/n}F(t+hj/n).
$$
For any nonzero positive Laplace law finite at $t$ one has
$$
 \lim_{n\to\infty}\frac{\log(1+Q_n(d)/F(t))}{4\sqrt{nh}}=\sqrt{(d-D)_+}.
$$
[Part 2](2-comparison.md) gives the proof, an explicit finite-order bound on the tilted weight below $d-\eta$ and a polynomial extremal property. The normalization and optimality question in C are different from pointwise polynomial extremality here.

**C. Best possible response at bounded cost.** Return to the density assumptions of A. Now $[a,b]$, $0<a<b$, denotes the interval of total separations. Minimize the normalized reading $\int F\,d\sigma/F(a)$ over real signed measures supported in $[a,b]$ of total variation at most $A$. Require the response $u(E)=\int e^{-sE}d\sigma(s)$ to be nonnegative on the full energy ray and $u(0)=1$. With $\Phi(A)$ denoting this infimum,
$$
 \lim_{A\to\infty}\frac{-\log\Phi(A)}{\sqrt{\log A}}
   =2\sqrt{\frac{bD}{\mathcal K(a/b)}} ,
 \quad
 \mathcal K(k)=\int_0^{\pi/2}(1-k^2\sin^2\theta)^{-1/2}d\theta .
$$
[Part 3, §§1–4](3-cost.md) proves matching bounds for arbitrary measures and finite sums. For separate absolute errors at most $\delta F(a)$, with $F(a)$ a fixed reference, the same leading constant holds for the optimal worst-case upper reading on replacing $A$ by $1/\delta$. [Part 3, §§5–6](3-cost.md) proves this and its dual meaning as the largest undetectable additive constant in positive Laplace approximations. The constant is an asymptotic for each fixed true law. It gives no uniform finite-order onset over unknown laws and makes no optimality assertion for nonlinear or dynamics-specific methods.

**D. Exact finite-data ambiguity.** For every fixed finite set of positive times and every $\mu>0$, [the control theorem](3-control.md) constructs two systems of finitely many real free scalar fields with canonical local translation charges. They agree on both connected $G_{12,12}$ and $G_{00,00}$ at all prescribed separations and have Hamiltonian gaps $\mu$ and zero. They also agree on any linear combinations of those data. The number of fields and masses may depend on the list. The examples concern what follows from field and charge assumptions alone. Neither model is proposed as a Yang–Mills vacuum.

## Consequence for the selected phase and what remains open

For example, apply B to the single shear $F=G_{12,12}$ after taking $F_\ell(t)=F(t)-2F(t+\ell)+F(t+2\ell)$, $\ell>0$. This multiplies the spectral law by $(1-e^{-\ell E})^2$, preserving its lower edge by Part 1, including the zero-edge case. Denote the sum with $F_\ell$ by $Q_{n,\ell}$. If for some $0<\epsilon<4\sqrt{hd}$ and arbitrarily large $n$ in that same phase one can show
$$
 \log(1+Q_{n,\ell}(d)/F_\ell(t))\le (4\sqrt{hd}-\epsilon)\sqrt n ,
$$
then B and the prior comparison give
$$
 m\ge \frac12\left[d-\left(\sqrt d-\frac{\epsilon}{4\sqrt h}\right)^2\right]>0 .
$$
All the input times lie in $[t,t+2h+2\ell]$. No bound of the displayed type has been established here for physical SU(2). Estimating each term by its absolute magnitude can lose exponentially in $n$, since the signs of the $b_{nj}$ alternate (the polynomial has $2n$ positive roots counted with multiplicity). The sum of their magnitudes with the exponential factors is $T_n(2e^{dh/n}+1)^2$.

These are continuum statements. If the readings are approached on the [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) route, fix $n$ first. At fixed physical period take the mesh to zero before the prescribed volume refinement. Use the required identification of the selected phase. For distributional data the point readings require the separated-point limit after the physical limits, with the necessary regularity. Only then use increasingly fine time arrays. A size comparison at fixed regulator, such as [#6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358), controls changes between volumes. It supplies no bound on the initial level of this sum and permits no interchange of limits. We assume no automatic transfer from an unidentified mixture.

[Prior results and sources](README.md) · [Checks and limits](audit.md)
