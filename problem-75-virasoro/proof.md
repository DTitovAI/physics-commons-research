# A signed integer count bounds the Virasoro primary gap

Consider a compact unitary bosonic two-dimensional CFT with a unique vacuum, equal left and right central charges, integer spins, and a modular-invariant torus partition function. Primary degeneracies are nonnegative integers. The theorem and the rational parameters of each certificate are listed in the README. Both signs of spin and all admissible chiral primary sectors enter the proof.

## Modular functionals

Write $b=(c-1)/24$, $k=|h-\bar h|$, $t=\min(h,\bar h)$, and $\Delta=k+2t$. For a table $a_{mn}$ define
$$
F(h,\bar h)=e^{-2\pi(h+\bar h-2b)}
 \sum_{m,n}a_{mn}
 L_m^{-1/2}(4\pi(h-b))L_n^{-1/2}(4\pi(\bar h-b)).
$$
Only odd $m+n$ occur. These are odd modular derivatives at the self-dual modulus. One direct derivation uses a coordinate $z$ in which modular inversion sends $z$ to $-z$. The one-sided primary kernel is proportional to
$(1-z)^{-1/2}\exp[-2\pi(h-b)(1+z)/(1-z)]$.
The Laguerre generating function gives the displayed factors. An odd mixed derivative annihilates an invariant partition function. The convergence assumption permits finite differentiation at the self-dual point.

A positive-spin chiral primary contributes $F(k,0)-F(k,1)$, and a negative-spin chiral primary contributes $F(0,k)-F(1,k)$. The vacuum contributes
$$V=F(0,0)-F(1,0)-F(0,1)+F(1,1).$$
These subtractions remove the level-one vacuum null state on each side with zero weight. Consequently $V+\sum_i d_i F_i=0$, with $F_i$ the appropriate bulk or chiral value.

## Integer contradiction

Suppose the gap is at least $g$. Let $E$ be the indicated upper window endpoint and define
$$
M=N^{\rm bulk}_{s=+1}(1\leq\Delta<E)
   +N^{\rm chiral}_{s=+1}-N^{\rm chiral}_{s=+2}.
$$
All three counts are finite and $M$ is an integer. The sign on the last term accounts for a chiral character whose subtracted term has spin $+1$. Let $I_i$ be the signed indicator of this count. For $w=+1$ and $w=-1$, the supplied functionals each satisfy $F_i+w I_i\geq0$ for every allowed primary. Summing with nonnegative degeneracies gives $w M\ge V_w$. The rational coefficient tables certify $V_+>3$ and $V_->-4$. Thus $M\ge4$ and $M\le3$. The assumed gap is impossible, including equality at $g$. Since $g<1$, unitarity and integer spin make the resulting light primary a scalar.

## Coverage and the independent verification

At a fixed charge remove the positive exponential from $F$ and call the remaining polynomial $P_\pm(k,t)$, with the sign indicating which weight is larger. Each finite spin below the cutoff is checked on its full half-line, on both sides of the spin-one window endpoint. For the infinite spin tail expand $P_\pm(K+n,t)$ in powers of $n$. Each coefficient is certified nonnegative for $t\ge0$. Chiral states are checked separately, including all $k\ge K$. The generation step uses finite grids and floating point. Every assertion above uses interval proofs on continuous domains and exact integer counts.

The independent Arb program generates the Laguerre polynomials by their three-term recurrence. It forms the coefficients in $k$ by differentiating the left factor of each oriented product. On a finite interval it shifts the polynomial to the midpoint and evaluates the resulting Taylor polynomial with enclosing real balls. Where the indicator is active, it adds the Taylor polynomial of the exponential and bounds its absolute Lagrange remainder before accepting a sign. Otherwise it bisects the interval. On an unbounded ray, a positive Taylor-coefficient expansion covers the far tail. The finite prefix is checked with the same midpoint test.

## Extension to an interval of charges

Take $c_*$ to be the upper endpoint, put $b_*=(c_*-1)/24$, and set $u=(c_*-c)/24\in[0,\varepsilon]$. At fixed spin, the full bulk value at $(c,t)$ equals its value at $(c_*,t+u)$, including the exponential. An unweighted half-line stays within the certified domain. With weight $+1$ the condition beyond the upper window edge is already stronger than the condition inside. With weight $-1$ we explicitly extend the inside check by $\varepsilon$ in $t$. This verifies the physically fixed window $1\le\Delta<E$ at every charge in the interval.

For either orientation and each $k\ge1$, the chiral polynomial after the same shift is
$$P_\pm(k,u)-e^{-2\pi}P_\pm(k-1,1+u).$$
It is checked together with the chiral indicator over the entire interval of $u$. For $k\ge K$, real interval coefficients enclose its expansion in $k-K$ uniformly in $u$ and a univariate sign proof covers the ray. The vacuum is checked by applying the same shift to its four terms and enclosing the strict threshold over $u$. The interval enclosures cover both endpoints and every intermediate charge.

Fitzpatrick and Li developed integrality constraints for the modular bootstrap. Benjamin, Langhoff, Li and Thaler used spin-one windows near $c=1$ and obtained the restricted bound of 0.041 with parity and no extra currents. The public project had already reported the unrestricted bound 0.10. The submitted contribution is the stronger numerical exclusion certified by the attached original rational functionals. [Fitzpatrick and Li](https://arxiv.org/abs/2308.08725) · [Benjamin et al.](https://arxiv.org/abs/2611.07011) · [OpenPhysics-Bench Problem 75](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-virasoro-gap-c1003)
