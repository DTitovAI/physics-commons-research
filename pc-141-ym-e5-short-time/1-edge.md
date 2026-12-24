# YM-E5 · Part 1. The energy edge from a bounded interval

A conditional contribution to the [SU(2) continuum gap](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E5/). We derive a test in one physical phase, conditional on the field hypotheses below. The construction of that phase and positivity of its gap are not supplied here.

## 1. The relevant energy law

Consider a positive-metric four-dimensional vacuum Wightman theory of local Hermitian bosonic tensor fields on a common invariant domain, with tempered distributions, proper orthochronous covariance, forward joint spectrum, a cyclic unit vacuum and a unique translation-invariant line. Assume a symmetric conserved stress tensor with the reflected tensor adjoint and the compact Euclidean Ward identity of [Rubtsov, Section 1, equation (1)](https://github.com/rgbeast/ym-spin-two/blob/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md). Take a nonzero vacuum complement and let $m$ be the bottom of its Hamiltonian spectrum. The forward spectrum and uniqueness imply that the kernel is precisely the vacuum line. The complement has finite lower edge, possibly zero.

For use with Yang–Mills, all of these conditions and the identification of this representation with the full specified curvature-field phase are inputs. We explicitly use the following prior comparison from [Theorem 1, equation (2)](https://github.com/rgbeast/ym-spin-two/blob/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md) and the stress spectral decomposition there as hypotheses. With $D$ the lower mass edge of the timelike spin-two part,
$$
                 m\le D\le 2m .                                            \tag{1}
$$
We do not independently prove that comparison here. In particular the analytic conclusions from Section 2 onward can be read just with (2)–(3) below, without (1). The comparison enters only in the implication for the whole Hamiltonian.

At zero spatial displacement use the combination from [Rubtsov, Corollary 12](https://github.com/rgbeast/ym-spin-two/blob/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md)
$$
 F(t)=15G_{12,12}(t)-G_{00,00}(t),\quad t>0 .
$$
Here $t$ is the entire physical separation. The variable in that reference has an additional two time units, so its $Y(s)$ equals our $F(s+2)$. We use the unweighted timelike mass measure $d\sigma_2=M^4 e^M d\theta_2$ of that reference. One may restrict the tests throughout to total times above two. More generally the unweighted shell law gives the formula at every positive total separation by temperedness. Use the same stress normalization, the reflected adjoint and vacuum subtraction before taking the difference. A point in space samples **all** spatial momenta. No insertion pairs coincide. For mass $M>0$ put $k=\sqrt{E^2-M^2}$. With positive constants absorbed into the mass law $\sigma_2$,
$$
 F(t)=\int_D^\infty e^{-tE}w(E)dE,\qquad
 w(E)=2\pi\int_{0<M<E} k\left(\frac{15}{2}+5\,\frac{k^2}{M^2}\right)d\sigma_2(M).    \tag{2}
$$
To verify the coefficients use $\pi_{ab}=p_a p_b/M^2-g_{ab}$, $g=\mathrm{diag}(1,-1,-1,-1)$, and $\Pi_{ab,cd}=(\pi_{ac}\pi_{bd}+\pi_{ad}\pi_{bc})/2-\pi_{ab}\pi_{cd}/3$. With $r=k^2/M^2$, spherical averaging gives $\overline{\Pi_{12,12}}=1/2+r/3+2r^2/45$ and $\Pi_{00,00}=2r^2/3$. The scalar contribution cancels by $\overline{p_1^2p_2^2}=k^4/15$, also for the null $p^{\otimes4}$ part. The forward shell element gives $2\pi k\,dE$ after angular integration.

The mass law may be singular, including isolated poles. Nevertheless $w$ is nondecreasing, positive at every energy strictly above $D$ and locally finite, by (2) and finiteness of all positive-time readings. For every $\eta,\epsilon>0$,
$$
 c_\eta {\bf1}_{[D+\eta,\infty)}(E)\le w(E)
 \le C_\epsilon e^{2\epsilon E}{\bf1}_{[D,\infty)}(E)                              \tag{3}
$$
with positive finite constants. For the upper bound integrate over $[E,E+1]$ against $e^{-2\epsilon u}$, fixing an energy unit. One can also use a polynomial bound by temperedness.

Alternatively use just the single shear $G_{12,12}$ with **its own** energy edge $D_{\rm sh}$. Its spin-two angular factor is $1/2+r/3+2r^2/45$, and it has nonnegative scalar weight proportional to $k^5/M^4$ after radial integration and possible null weight proportional to $E^5$. All terms are nondecreasing. Then $m\le D_{\rm sh}\le D\le2m$, and the same proofs hold with $D_{\rm sh}$ throughout. This avoids cancellation between readings of two components. The two edges need not coincide.

## 2. An exact test

For each $n$ choose any $n$ distinct times $t_1,\ldots,t_n$ in a fixed physical window $[a,b]$ with $0<a<b<\infty$. These are times on one side of the reflection plane. They need not be nested or well separated. Put $S_n=\sum t_j$, $G_n=(F(t_i+t_j))_{ij}$ and
$$
 R_n=\min_{\sum c_i=1} c^* G_n c
     =(\mathbf1^*G_n^{-1}\mathbf1)^{-1}.
$$
Linear independence of distinct exponentials on an interval and (3) give strict positivity. The constraint fixes the response at energy zero, even though physical vacuum weight has already been subtracted. For any fixed positive reference $R_*$ with the same units, we claim
$$
 \boxed{\quad\lim_{n\to\infty}\frac{-\log (R_n/R_*)}{4\sqrt{2S_n}}=\sqrt D.\quad}      \tag{4}
$$
One must include any common extra time shift of the probes in $S_n$.

## 3. The flat half-line calculation

First take the density $\mathbf1_{[d,\infty)}$ with $d\ge0$. In $x=E-d$ the constraint is evaluation at $x=-d$. An orthonormal basis on $[0,\infty)$ of the span of $e^{-t_i x}$ is given by the inverse Laplace transforms
$$
 \mathcal L f_j(z)=\frac{\sqrt{2t_j}}{z+t_j}
             \prod_{i<j}\frac{z-t_i}{z+t_i}.
$$
This is the usual orthogonalization of real exponentials. Distinct poles give membership by partial fractions. Evaluation at $z=t_i$ gives orthogonality to every earlier exponential, and Plancherel on the imaginary axis gives norm one because the factors have modulus one there. The flat minimum is the reciprocal of $K_n(-d)=\sum_{j=1}^n |f_j(-d)|^2$, by Cauchy–Schwarz with equality in the evaluation direction.

For $x\ge0$ the inverse transform is a convolution with factors $\delta_0-2t_i e^{-t_i x}dx$. Each simplex integral in this finite expansion continues to $x=-d$. Reversing the sign contributes one minus sign per integration, cancelling all signs in the expansion. For a subset $I$ of earlier indices the integrand after reversal, apart from the coefficient $\prod_{i\in I}2t_i$, is
$$
 \exp\left(t_j(d-\textstyle\sum v_i)+\sum_{i\in I}t_i v_i\right),\quad
 v_i\ge0,\quad\sum v_i\le d.
$$
It lies between 1 and $e^{bd}$. With $e_k$ the elementary symmetric polynomial and $A_j=2\sum_{i<j}t_i$, this gives
$$
 \sum_{k<j}e_k(2t_1,\ldots,2t_{j-1})\frac{d^k}{k!}
 \le \frac{f_j(-d)}{\sqrt{2t_j}}
 \le e^{bd}\sum_{k\ge0}\frac{(A_jd)^k}{(k!)^2}
 \le e^{bd+2\sqrt{A_jd}}.                                                       \tag{5}
$$
The last estimate keeps only diagonal terms of the square of an exponential series. In particular $K_n(0)=2S_n$ exactly.

For $d>0$ use just $j=n$, $k=\lfloor\sqrt{A_nd}\rfloor$. In $k$ independent draws with probabilities $2t_i/A_n$, the chance of all distinct indices is $k!e_k/A_n^k$. Bounding already used probability by $2b l/A_n$ after $l$ draws gives the lower bound
$$
 \prod_{l=0}^{k-1}(1-2b l/A_n)\ge e^{-O_{b,d}(1)}
$$
for large $n$, since $k^2=O_d(A_n)$. Inserting this term into (5) and applying Stirling gives $\log f_n(-d)\ge 2\sqrt{A_nd}-O_{a,b,d}(\log n)$. The upper bound for the whole sum follows from (5). Consequently
$$
 \log K_n(-d)=4\sqrt{2d S_n}+O_{a,b,d}(\log n).
$$
The constants are independent of the minimum spacing. At $d=0$ the exact answer is $\log K_n(0)=\log(2S_n)$.

## 4. Passing to the physical energy law

For $0<\epsilon<a$ multiply the exponential sum by $e^{\epsilon E}$ in the upper comparison in (3). This replaces every $t_i$ by $t_i-\epsilon$ and leaves evaluation at zero unchanged. Write $R_n^{\rm flat}(d;t)$ for the minimum in the flat model. Taking infima over the same coefficient constraint,
$$
 c_\eta R_n^{\rm flat}(D+\eta;t)\ \le\ R_n\ \le\
 C_\epsilon R_n^{\rm flat}(D;t-\epsilon).
$$
After taking the negative logarithm and dividing by $4\sqrt{2S_n}$ the liminf is at least $\sqrt{D(1-\epsilon/a)}$ and the limsup at most $\sqrt{D+\eta}$. First take $n$ to infinity, then let the two fixed auxiliary parameters go to zero. No assumption on the size of $w$ near $D$ was used and the argument includes $D=0$. This proves (4). When (1) holds the limiting square lies in $[m,2m]$.

[Rubtsov's earlier compact-interval test](https://github.com/rgbeast/ym-e10/blob/ec5668bc8151bb25fd819328c6562914b4fa2aa6/phase.tex) uses largest generalized eigenvalues and density of exponential spans. Formula (4) concerns a normalized minimum on a triangular array, and gives a rate even if all nodes approach one time. This reduction alone does not give a sign for the limiting quantity in the physical theory.

