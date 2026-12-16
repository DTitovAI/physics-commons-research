# Maximal Rényi entanglement for bounded finite range

Denis Titov · Independent researcher

## Theorem and quantifiers

Consider the pure product state problem of [PC-5540](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5540) on open finite chains, arbitrary length and cut. Take the supremum separately for static and measurable driven Hermitian Hamiltonians, with diameter at most $R$, site dimension $d$ and incident strength at most one as in [upper.md](upper.md). Nonuniform couplings are allowed. For strength $g>0$ replace $t$ below by $gt$. Zero time or zero strength gives zero entropy. Fix $0<\alpha<1/2$ and put $D=d^R$.

For $t\ge1$ both maximal entropies have order
$$
 \boxed{t+1/\alpha}.
$$

For $0<t\le1$ put $x=\alpha\log(1/t)$, $\delta=\log D-4x$, $\delta_\pm=\max(0,\pm\delta)$. The orders are
$$
 \begin{aligned}
 E_{\rm stat}^{\max}&\asymp e^{-2x}\left(1+\min\left\{\alpha^{-1},\frac{\log(e+1/x)}{x}\right\}\right),\\
 E_{\rm drive}^{\max}&\asymp e^{-2x}\left(1+\log\left(1+\frac1{\sqrt\alpha+\delta_-}\right)+\frac{\delta_+^2}{\alpha}\right).
 \end{aligned}
 \tag{A}
$$
The quotient at $x=0$ means infinity. Constants are independent of length, $t$ and $\alpha$. The driven crossover has a logarithmic term even though the large-time answer has no log loss.

All upper bounds and the driven lower bounds hold for every fixed $d\ge2,R\ge1$. The matching static examples use fixed $d=14,R=1$ and therefore work for every $d\ge14,R\ge1$. They also embed in $d,R$ with $d^b\ge14,\ R\ge2b-1$ by simulating one site on $b$ adjacent sites, extending the terms by zero outside the local code spaces. This solves the scaling question for the general bounded-local-data class in the sense of universal upper estimates with matching examples at fixed finite parameters. It does not assert matching static lower bounds for every preassigned smaller alphabet at the smallest range, in particular $d=2,R=1$. The existence statement permits different Hamiltonians for different targets. No thermodynamic limit or growing local resource is taken.

## Ingredients and normalization

Write $s_i$ for the Schmidt amplitudes in nonincreasing order. We estimate $Z=\sum_i s_i^{2\alpha}$, so $\log Z\le E_\alpha\le2\log Z$. Across the cut a vector of rank $r$ within norm $\epsilon$ implies $s_{r+1}\le\epsilon$ by singular value truncation. Product unitaries preserve the list. For any $0<t\le1$ the two-site evolution taking $00$ to $\cos(t/2)00+\sin(t/2)11$ yields
$$
 E_\alpha\ge c\,t^{2\alpha}=c e^{-2x}.
 \tag{B}
$$
Indeed for $p=\sin^2(t/2)\le1/4$ the trace exceeds one by at least $p^\alpha-p\ge p^\alpha/2$. Conversely, removing the cut bond gives a rank-one state within $Jt$ by Duhamel's formula, so $s_2\le Jt$ for both classes.

The complete constructions and estimates used below are [the local time record bounds](upper.md), [driven prefix encoder](driven.md) and [static synchronized returns](static.md). In particular the large-time upper bound is proved in `3 of the first file.

## Static short times

Let $y=\log(1/t)$. For $y$ below a sufficiently large constant, (A) is of order $1/\alpha$, with the upper supplied by the first rank bound in [upper.md](upper.md) at time at most one. For larger $y$ the static Taylor bound there has error at most $e^{-qy/2}$ for all $q\ge1$. Thus, in addition to the $C/\alpha$ bound,
$$
 Z\le 1+\sum_{q\ge1}\exp\!\left(C\sqrt{(q+1)\log(e+q+1)}-xq\right)
 \tag{C}
$$
up to including a fixed number of initial coefficients from index 2, bounded by $C e^{-2x}$ in the sum. Here and below one can round all rank envelopes up to increasing integers. For $0<x\le 1$ put $Q=\lceil B_0 x^{-2}\log(e+1/x)\rceil$. For large constant $B_0$ and $q\ge Q$ the square-root term is at most $x q/2$ by monotonicity of $\log(e+q)/q$ and direct substitution. The first $Q$ terms and the geometric tail give $\log Z\le C x^{-1}\log(e+1/x)$. For $x\ge1$ retain the precise Taylor error $C(Ct)^q$. For $x$ above a fixed large constant, summing the bands gives $Z-1\le C e^{-2x}$ since each has factor $e^{-2xq} C^{2\alpha(q+1)}$ and subexponential-in-$q$ rank. For bounded $1\le x\le C_0$ use (C) at one, increasing constants. This proves the static upper bound.

For the lower bound define $r=\min(\alpha^{-1},x^{-1}\log(e+1/x))$. When $r$ is bounded use (B). Otherwise $x$ is small and $x r\le C\log(e+r)$. This follows by evaluating the increasing function $u/\log(e+u)$ at $x^{-1}\log(e+1/x)$. Choose $n=K\lfloor\log_2 K\rfloor$ between $c_0 r/4$ and $c_0 r$, possible for large $r$ since successive values have bounded ratio. Estimate (S) of [static.md](static.md) gives
$$
 \log Z\ge c n-C\alpha n^2-C x n^2/\log(e+n).
$$
For a fixed sufficiently small $c_0$ and then large $r$ the last two terms together cost at most $cn/2$. This proves the first line of (A).

## Driven short times

Use (1) in [upper.md](upper.md) in bands starting at $3D^k+1$, and the rank-one estimate for indices 2 and 3. Absorb any factor $e^{C\alpha(k+1)}$ into the Gaussian at the expense of constants. This gives
$$
 Z\le 1+C e^{-2x}\sum_{k\ge0}e^{\delta k-c\alpha k^2}.
 \tag{4}
$$
For $\delta\le0$ the series is bounded by $C(1+(\sqrt\alpha+\delta_-)^{-1})$, by taking the smaller of the Gaussian and geometric bounds. If $\delta_-\ge1$ take $\log(1+u)\le u$. Otherwise $x$ is bounded and the prefactor is bounded below. For $\delta>0$ complete the square to bound the sum by $C\alpha^{-1/2}e^{C\delta^2/\alpha}$. This proves the upper bound.

By (D) in [driven.md](driven.md), summing over the disjoint index bands $D^{k-1}<i\le D^k$ and including $i=1$ separately, for every $m\ge1$ some allowed output satisfies
$$
 Z\ge \tfrac12 e^{-2x-C\alpha m^2}
 \sum_{k=0}^{m-1} e^{\delta k}.
 \tag{5}
$$
The baseline (B) always applies to the supremum. If $w=(\sqrt\alpha+\delta_-)^{-1}$ is large use $m=\lfloor w\rfloor$. Then $x$ is bounded, $\alpha m^2\le1$ and the sum is at least $m/e$. This gives the logarithmic term. If $\delta>0$ and $\delta^2/\alpha$ is large choose $m=1+\lfloor c_1\delta/\alpha\rfloor$ for small fixed $c_1$. The last summand alone gives $\log Z\ge c_2\delta^2/\alpha$ since $0<\delta\le\log D$. Taking the better lower bound suffices. This proves the second line of (A).

## Lower bounds for all longer times

Rescale each time-one generator by $1/t$ and stretch its profile to get the time-one lower bounds at $t\ge1$. For the linear term use the engineered hopping chain of the type in [review #1204](https://github.com/OpenRSI-Foundation/physics-commons/issues/1204), here with alternating occupations. On $2m$ sites, take the real one-particle rotation obtained in the symmetric power of degree $2m-1$ from the plane rotation by $\pi/4$. It is generated over time $t$ by imaginary nearest-neighbour hopping with magnitudes $\pi\sqrt{j(2m-j)}/(4t)$. This follows by differentiating the normalized symmetric monomials, replacing one of the two variables at a time. Choose $m=\lfloor t/2\rfloor$ for $t\ge2$, so incident strength is below one. On occupations the induced fermion hopping is a two-site qubit term of the same norm, since adjacent moves have no intervening signs.

Fill the even-indexed monomials (indices start at zero). The occupied projector is half the identity plus half the symmetric power of $\operatorname{diag}(1,-1)$. After rotation that reflection becomes the coordinate exchange, whose symmetric power reverses the sites. The evolved occupied orbitals can therefore be taken to be the $m$ symmetric mirror pairs. Their wedge has $2^m$ equally weighted, differently paired occupation words across the cut, giving $m\log 2$. This also embeds in higher dimensions. Bounded remaining times use the time-one examples. Taking the better example proves the stated sums up to constants.
