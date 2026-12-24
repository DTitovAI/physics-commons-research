# 4. Resolution bounds and what remains for YM-C12

## 4.1. A calibrated initial length

Let $R$ be as in [section 3](3-action.md). By (8) the measure $\nu$ gives at least $\gamma=\eta/256$ to $l/R\le E\le U/R$. On this interval
$$
              1-\lambda\ge l/(2R),\qquad \lambda\ge e^{-U/R}
$$
after increasing the minimum scale. For any polynomial $P_n$ of degree at most $n$ with nonnegative coefficients normalized by $P_n(1)=1$, we have $\lambda^n\le P_n(\lambda)\le1$ on $[0,1]$. Consequently
$$
 \left(\frac{\int(1-\lambda)^2 P_n(\lambda)^2\,d\nu}
 {\int P_n(\lambda)^2\,d\nu}\right)^{1/2}
 \ge \frac{\sqrt{\gamma}\,l}{2R}e^{-Un/R}. \tag{12}
$$
We used $\nu([0,1])\le1$. This also covers powers of $Q=(1+T)/2$.

At length $R$, the denominator for $Q^R$ is at least $\gamma e^{-2U}$. In the numerator write $x=1-\lambda$ and bound $x^2(1-x/2)^{2R}\le x^2 e^{-Rx}\le4e^{-2}/R^2$. Thus
$$
 D_R\asymp R^{-1},\qquad X_R=\tfrac12\log b+O(1). \tag{13}
$$
All constants are uniform. If the quotient in (12) is at most $K F_N(b)$, taking logarithms gives
$$
 n\ge \frac R U\big(ab-(p+1/2)\log b-O_K(1)\big).
$$
This cost applies to the anchored measure and to the indicated nonnegative coefficients. It does not establish sufficiency or apply to arbitrary signed extrapolation, adaptive changes of the probes or unrelated algorithms.

## 4.2. Exact tail criteria

Set $X_\infty=\lim_n X_n$ and
$$
 S_j(b)=\sum_{k=0}^{j-1}(X_{2^{k+1}R}-X_{2^kR}),\quad
 S(b)=\sup_j S_j(b),\quad H(b)=ab-(p+1/2)\log b .
$$
Every difference is nonnegative by section 3. The finite sums consist of differences of integrated action measurements (11) with prescribed limits. We have $X_\infty=X_R+S(b)$ in the extended sense. By (A), $0\le m\le 2U/\sqrt b$, so for large $b$, $m/2\le 1-e^{-m}\le m$. For any family of the specified vacua at large real $b$ the following statements hold, with constants uniform in $b$.

* $m\ge c F_N(b)$ for some $c>0$ if and only if $S_j(b)\le H(b)+C$ for **all** finite $j$.
* $m\le C' F_N(b)$ for some $C'<\infty$ if and only if $S(b)\ge H(b)-C$. Equivalently, allowing one additional unit in the constant, some finite $j(b)$ reaches the latter threshold at each $b$.
* The leading logarithmic rate is equivalent to $S(b)/b\to a$. A bounded error about $H(b)$ in both directions gives exactly the order comparison, with no convergence of the prefactor implied.

These follow by taking logs, (13) and $-\log F_N(b)=ab-p\log b+O(1)$. The supremum convention retains $m=0$ for the upper-bound test. No control of $S$ of either required strength has been established.

## 4.3. Comparing neighbors without differentiating a spectral edge

For the comparison of $s$ and $s+1$ one may use the same frozen probes at both endpoints. For example, give the four bounded candidates from the two scales weight $1/8$ each, keeping the fixed plaquette and dense weights. The change of constants in (13) is harmless and $X_\infty$ is unchanged. If the same sequence of volumes realizes both target states, take (11) integrated from $s$ to $s+1$, then the volume and family limits and finally the length limit. For positive gaps this gives $X_\infty(s+1)-X_\infty(s)$. For distinct sequences take the two independent integrals from zero before subtracting. An integral along one sequence need not have the desired states at both ends.

Suppose these gaps are positive for all $s\ge B$ and $X_\infty$ bounded on $[B,B+1)$. For $u$ in this base interval and integers $j\ge0$ the residuals
$$
 r(s)=X_\infty(s+1)-X_\infty(s)-a+p\log(1+1/s)
$$
satisfy
$$
 \sum_{k=0}^{j-1}r(u+k)=
 (X_\infty+\log F_N)(u+j)-(X_\infty+\log F_N)(u).
$$
Uniform boundedness of these **signed** partial sums is necessary and sufficient for comparison. Absolute summability uniformly over base points is sufficient. A one-sided drift of $1/s$ can change the power of $b$ even with the correct exponential rate. Testing integers alone omits the uniformity over $u$.

## 4.4. An attempted shortcut that fails

There is an exact control for arbitrary finite moment length, even without observation noise. Fix large $b$ and any integer $M\ge0$. Work with abstract transfer spectra and use $M+2$ distinct nodes $x_i=1-\lambda_i$ in increasing order. The first two correspond to energies $F_N(b)/b$ and $F_N(b)$ respectively, and all others to energies between $2/R$ and $3/R$. Take
$$
                         w_i=\frac{1}{\prod_{j\ne i}(x_i-x_j)}.
$$
These weights alternate in sign and annihilate every polynomial of degree at most $M$ on the nodes. Indeed the coefficient of degree $M+1$ in the Lagrange interpolation formula for such a polynomial is zero. The positive and negative parts have equal mass and, on normalizing separately, give two probability measures with identical first $M$ moments and distinct lowest energies. Add the same mass at $1/R$ in energy to both, for instance by mixing each equally with that point mass. The two different edges persist.

This produces **exactly identical** quotients through any prescribed length $n$ by taking $M=2n+2$ since the integrands in both moments are polynomials in $x$. Yet the gap ratio between the two examples is $b$, and both have the same leading logarithmic rate. One may use any common mixture on higher scales in addition, retaining a fixed positive weight at $1/R$. This control tests inference from the scalar spectral data alone. It does not claim matching all local Wilson expectations, realization by Wilson laws, or impossibility of a stronger Wilson estimate.

[Checks, attribution and scope](audit.md)
