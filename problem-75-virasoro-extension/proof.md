# Low-lying scalar dimensions near central charge one

Consider a compact unitary bosonic two-dimensional CFT with equal central charges $c_L=c_R=c$, integer spins, a unique vacuum, a discrete spectrum and a convergent modular-invariant torus partition function. Order the nonvacuum scalar Virasoro primaries by dimension, counting multiplicities. The exact thresholds are in the [theorem and certificate manifest](claims.json). This assertion constrains the spectrum of every theory satisfying the hypotheses. It does not construct a theory at the central charge in question.

## Common crossing identity

For $b=(c-1)/24$, use the finite odd Laguerre-derivative functionals
$$F(h,\bar h)=e^{-2\pi(h+\bar h-2b)}
\sum_{m+n\ {\rm odd}} a_{mn} L_m^{-1/2}(4\pi(h-b))L_n^{-1/2}(4\pi(\bar h-b)).$$
The coefficients are exact rationals. In self-dual coordinates, inversion sends $z,\bar z$ to $-z,-\bar z$. Applying the Laguerre generating function to $(1-z)^{-1/2}\exp[-2\pi(h-b)(1+z)/(1-z)]$ gives the odd derivative representation. Modular invariance makes the odd crossing derivative vanish. The vacuum contributes $V=F(0,0)-F(1,0)-F(0,1)+F(1,1)$. A positive chiral primary of spin $k>0$ contributes $F(k,0)-F(k,1)$, and a negative chiral primary contributes $F(0,k)-F(1,k)$. Bulk primaries have the displayed unsubtracted value. Denote those contributions uniformly by $F_i$. Then $V+\sum_i d_iF_i=0$ with integer multiplicities $d_i\ge0$. [Earlier construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/229) · [Fitzpatrick and Li](https://arxiv.org/abs/2308.08725)

Define the integer
$$M(E)=N^{\rm bulk}_{s=+1}(1\le\Delta<E)+N^{\rm chiral}_{s=+1}-N^{\rm chiral}_{s=+2}.$$
It is nondecreasing in $E$ because its chiral terms are independent of $E$. For a sign $w=\pm1$ the proof imposes $F_i+w I_i(E)\ge0$, with $I_i$ the single-primary weight of this count. On a spectrum where these signs hold, $wM(E)\ge V$. For the first-primary bounds the two point functionals have $V_+>3$ and $V_->-4$ assuming all primaries have dimension at least the tested gap. The same integer would have to satisfy $M\ge4$ and $M\le3$. Every nonvacuum primary with $\Delta<1$ has zero spin by unitarity and spin integrality.

## A second scalar and an isolated first scalar

Suppose exactly one scalar lies below a proposed second threshold $G<1$, at dimension $d$. The point result puts it below $1/25$. A multiplicity greater than one would itself give a second scalar. Remove this one copy from the crossing sum. The remaining nonvacuum primaries have dimension at least $G$, so the profile inequalities imply
$$M(E_l)\ge\lceil V_l+F_l(d/2,d/2)\rceil,\qquad
M(E_u)\le\lfloor -V_u-F_u(d/2,d/2)\rfloor.$$
The scalar has no weight in either signed spin-one window. At $E_l\le E_u$ a larger lower integer than the upper integer is impossible. Different dimensions may use different pairs of functionals. Interval arithmetic covers each entire reported interval, including its endpoints. A cover of $[0,1/25]$ excludes exactly one scalar below $G$. Existence of the first was proved already, so at least two scalars lie strictly below $G$. For $G=1/5$, the separate partial cover excludes all possible isolated first dimensions except the open interval recorded in the README. [Independent proof of the dimension cover](multiplicity.py)

## Third, fourth and fifth scalars

Let $N(H)$ count scalar primaries with $0<\Delta<H$, including multiplicities. For each certified $H$ the supplied functional satisfies
$$F_i+\mathbf 1_{i\ {\rm scalar},\ 0<\Delta_i<H}\ge0$$
on *all* nonvacuum representations, with every spin, both orientations and both chiral sectors. Treat one already proven light scalar at $d<H$ separately. Summing over the remainder gives $N(H)-1\ge V+F(d/2,d/2)$. An interval proof of $V+F(d/2,d/2)>k-2$ for every allowed $d$ then implies $N(H)\ge k$. These are cardinalities of conformal primaries. Descendants play no role in the count, and repeated dimensions are allowed. [Independent count check](count_scalars.py)

## Counts in disjoint dimension intervals

For a scalar interval $I=[l,H)$ let $N(I)$ count nonvacuum scalar Virasoro primaries with multiplicity. Write $I_i$ for the corresponding scalar indicator, zero on every spinning representation. A count certificate proves $F_i+I_i\ge0$ on every nonvacuum representation. Remove exactly $r$ already certified scalar copies, of dimensions $d_j$. Modular crossing gives
$$N(I)\ \ge\ V+\sum_{j=1}^r F(d_j/2,d_j/2)+\sum_{j=1}^r I_j.$$
For $l=0$ the last sum is $r$ whenever all the known bounds lie below $H$. For positive $l$ the verification conservatively replaces the last sum by zero. The verifier subdivides the full box for the known dimensions and proves that the resulting lower bound exceeds the desired integer minus one. A guarantee on a sorted dimension indexes a copy even when two dimensions coincide. Lower bounds for disjoint intervals can also certify *different values* of the scaling dimension. Intervals meet only at endpoints assigned to the interval on the right. On the left of a positive $l$, and at or above $H$, the code checks the stronger sign $F_i\ge0$.

For uniform counts at charges $c\in[c_0,c_*]$, first enclose the vacuum over the entire interval. A known scalar at dimension $d$ contributes exactly the reference-charge bulk value at dimension $d+(c_*-c)/12$. The verifier therefore enlarges each box on the right by $(c_*-c_0)/12$ before checking its known-scalar contribution. The prerequisite for a light dimension is checked from a covering union of already verified central-charge intervals. [Count verifier](count_scalars.py) · [Prerequisite checks](verify_all.py)

## Continuous charge intervals and unbounded tails

At a fixed signed spin let $k=|h-\bar h|$ and $t=\min(h,\bar h)$. Each bulk derivative is a polynomial in $k,t$ times its positive exponential. The independent proof uses enclosing real balls to establish each sign over every finite interval. It centers the polynomial in each subinterval, adding an exponential Taylor polynomial with an absolute remainder when an indicator is active. On unbounded dimension rays it checks the finite prefix and then all Taylor coefficients at a sufficiently large endpoint. For $k\ge K$ it expands in powers of $k-K$ and certifies every coefficient for $t\ge0$. Chiral differences are checked separately, including the infinite-spin tail. The optimization grids only generated the candidate coefficients.

To cover $c\in[c_0,c_*]$ let $u=(c_*-c)/24$. The bulk value at $(c,t)$ equals the value at $(c_*,t+u)$, including its exponential. For a fixed physical window a positive indicator can use the stronger unweighted constraint beyond its upper endpoint. A negative indicator needs its inside check extended by the maximum $u$. For a moving endpoint $E(c)=E(c_*)-(c_*-c)/12$, the endpoint in shifted $t$ coordinates equals $(E(c_*)-1)/2$ for all charges. The signed count is an integer at each individual $c$, so it may use this varying window. Vacuum and chiral terms are independently enclosed for every $u$ up to its maximum. [Interval arithmetic and Laguerre recurrence](audit.py)

## Relation to previous work

Fitzpatrick and Li developed modular count integrality. Benjamin, Langhoff, Li and Thaler applied spin-one windows to the near-one gap, obtaining $0.041$ at $c=1.003$ with parity and current restrictions. Our original accepted submission used independent unrestricted rational functionals. Here we reuse those published seeds, strengthen the unrestricted gap and bound additional ordered dimensions. Qualls and Shapere, and later Qualls treating chiral sectors, derived general bounds on successive primary dimensions. Kousvos, Piazza and Vichi, and separately Nakayama, studied four-point crossing and restrictions involving the OPE of the lightest scalar. Ooguri and Wang proved the appearance of an infinite tower in a vanishing-dimension limit along a conformal manifold. The finite counts here follow from the torus partition function at a fixed charge and have explicit rational dimension thresholds. We use no assumption about a scalar's self-OPE, a conformal manifold or parity symmetry. [Benjamin et al.](https://arxiv.org/abs/2611.07011) · [Qualls and Shapere](https://arxiv.org/abs/1312.0038) · [Qualls](https://arxiv.org/abs/1508.00548) · [Kousvos, Piazza and Vichi](https://arxiv.org/abs/2611.03565) · [Nakayama](https://arxiv.org/abs/2611.03217) · [Ooguri and Wang](https://arxiv.org/abs/2405.00674)

Mukhametzhanov and Pal obtained asymptotic fixed-spin counts, including Virasoro primaries, at large scaling dimension. The present inequalities use finite thresholds near the vacuum. Huang's November 2026 preprint describes a noneffective vanishing-gap result as $c\to1^+$ under parity symmetry and with no nonvacuum states at the unitarity bound. Its existence threshold does not specify a numerical interval of charges. [Mukhametzhanov and Pal](https://arxiv.org/abs/2003.14316) · [Huang, abstract and section 7](https://hexagonmath.org/pdf/2611.00300v1)
