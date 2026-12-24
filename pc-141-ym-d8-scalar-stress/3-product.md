# 3. Extracting a finite Wilson coefficient

## Converting the exterior estimate

Here are the precise additional inputs to the argument, including the large sphere in [section 2](2-flux.md). Use [Reference.opeDetermined](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Reference.lean) and [Valid.homogeneousWord and ExteriorExpansion.exterior](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/MSOrdinaryOPE.lean). These concern the submitted raw graph reference. They do not assert its equality with conventional perturbation theory.

Write $\lambda=e^{-t}$, $t\to+\infty$ (the variable $t$ here is independent of the trace multiplier in section 1). For homogeneous inputs of total weight $q$ at $\lambda w$ and any finite list of fixed separated spectators away from zero, the ordinary expansion through output weight $h$ is a sum over $j=0,\ldots,h$ of
$$
 \lambda^{j-q}\langle p_j(t,w)(0)\, \text{spectators}\rangle
$$
with error $O(\lambda^{h+1-q}(1+t)^M)$ in each fixed coupling coefficient. The polynomial dependence on $t$ is coefficientwise in the fields. The coefficients at $t=0$ sum to the ordinary product at the displayed shape $w$, by definition. Compact uniformity is used for separated $w$ and spectator configurations separated also from the **center**. One cluster point may equal zero.

This estimate transfers to X. In the raw estimate substitute the scalar series $g=f(u)=u+O(u^2)$ and apply the [formal conversion](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/FormalConversion.lean) $Z$ to every input and spectator. On each output of weight $j$ apply $Z^{-1}$ before taking the X exterior moment, which puts back $Z$ there. The inverse preserves each weight by recursion, and the maps are consistent under enlargement of cutoffs by nesting and inversion. At each order these operations are finite convolutions of multilinear moment coefficients and field maps. They preserve the powers of $\lambda$ and allow an enlarged finite $M$. For series inputs use finite coefficient sums of these polynomials. At $t=0$ this gives exactly conversion.ope by multilinearity of the ordinary reader. Only a finite basis is needed. The argument works for inhomogeneous spectators and uses **no** exterior estimate on the physically shrinking cluster at the same time as the matching limit.

## Projection by the spectator

Define the named quantity $C_{ij}(w;u)$ as the coefficient of $S$ after signed-axis projection of the weight-four output in the X product
$$
 P_{ij}^{[4]}(u)(w)\ S(0),\qquad w\ne0 .
$$
The superscript retains exact engineering weight four. Both input cutoffs and the output cutoff are four. Use the series for the physical Ward insertion, including all terms up to the requested order. Write $\mathcal C_{ij}(t,w;u)$ for the same projection on the exterior polynomial, so $C_{ij}(w;u)=\mathcal C_{ij}(0,w;u)$.

Average $W_{ij}(\lambda w;0,\ell v)$ over the unit sphere of spectator directions $v$ with probability measure, at fixed $\ell>0$. Denote this by $\overline W_{ij}$. We claim at each fixed order
$$
 \lambda^4\overline W_{ij}(\lambda w;0,\ell)
  =\mathcal C_{ij}(t,w;u)+O(\lambda(1+t)^M).
 \tag{1}
$$
Indeed, replace the two cluster labels by $P^{[4]}_{ij},S$. Discarded unit pieces leave bounded terms since at most one cluster point survives. For the retained labels use $q=8,h=4$. The weight-zero output is killed by the remaining centered spectator $S_0$ via unit deletion. Weights one through three are absent. On a field $V$ of weight four the exterior functional is
$$
 V\longmapsto\int_{S^3}
       \frac{\langle V(0) S_0(\ell v)\rangle_X}{G(0,\ell v)}
       \,\frac{d\Sigma_v}{\Omega}.
$$
It is signed-axis invariant by the frame law and the sphere measure. It takes $S$ to 1 exactly, since the spectator is centered. Averaging $V$ over the finite group before evaluating therefore gives precisely $\pi_S(V)$, including for series of fields. No inversion of a degenerate matrix of two-point functions is needed. Division preserves the error since $\ell$ is fixed and the denominator has nonzero constant term. This proves (1).

By (1), coefficients of the polynomial are independent of $\ell$, as also follows from their definition. They are uniquely recovered from the averaged moments because a polynomial tending to zero at $+\infty$ is zero. Thus they inherit full orthogonal tensor covariance from $W$ and, for $s>0$ and $|n|=1$,
$$
 \mathcal C_{ij}(t,sn;u)=s^{-4}\mathcal C_{ij}(t-\log s,n;u).
$$
The equality follows by replacing $\lambda$ with $\lambda s$ and comparing polynomials. In particular, evaluating at $t=0$ uses a polynomial identity, without setting the shrinking parameter to one inside an asymptotic error.

## Flux reading

Put $p(t;u)=\Omega n_i n_j\mathcal C_{ij}(t,n;u)$ and
$q(t;u)=\Omega\sum_i\mathcal C_{ii}(t,n;u)$, independent of $n$. At $x=0$ average the centered flux over $y=\ell v$ and denote the resulting formal series by $A(\rho,\ell)$. By compact uniformity in (1),
$$
 A(\rho,\ell)=p(-\log\rho;u)+O(\rho(1+|\log\rho|)^M)
$$
per coefficient. Section 2 gives $p=4-2b u^2+O(u^3)$, while the trace of $W$ gives $q=O(u^3)$. The two tensor structures are $n_i n_j$ and $\delta_{ij}$ by symmetry and isotropy around $n$. Their coefficients are fixed by these two contractions. Hence the absolute separated coefficient is
$$
 \boxed{ C_{ij}(w;u)=
 \frac{4(4-2b u^2)}{3\Omega |w|^4}
 \left(n_i n_j-\frac{\delta_{ij}}4\right)+O_K(u^3),\qquad n=w/|w| .}
$$
For unit $w$, $C_{nn}=2/\pi^2-bu^2/\pi^2+O(u^3)$. A transverse diagonal component is $-C_{nn}/3$ through this order. No unknown one-loop constant enters.

For a physical implementation, take fixed basis inputs in [OPEExpansion.uniformOnCompact](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/OperatorProducts.lean), form the indicated finite combination with the truncated Ward series and project the weight-four output. On every compact $K$ of nonzero $w$ the projected error is $O_K(u^{N+1})$ through order $N$ since the maps act in finite dimension. Equivalently one can use the bounded varying homogeneous stress label with that expansion, by the input-uniform estimate and multilinearity of the reference. The observable uses the homogeneous part of the input, avoiding any need to prescribe the OPE of an additional vacuum term.
