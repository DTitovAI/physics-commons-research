# 5. Which null directions acquire a signal?

Use the same tests and fixed one-run inputs. The following statements concern the Hermitian part of the separated form. Positivity on the full OS space is unnecessary.

## Strict positivity and rank

Inserting the $j=2$ heat identity of [section 4](4-maxwell.md) in $Q$ gives
$$
 Q(v,v)=\frac{\pi^2}{3072}\int_{s>0}\frac{ds\,d^3p}{(2\pi)^3\,2E}
                    s^2 |\widehat{h_v}(i\mathbf p,-E)|^2 .
$$
The support is a positive time distance from reflection. If this is zero, the entire transform vanishes on an open timelike set, so $h_v=0$ by the same continuation and Fourier uniqueness as before. Conversely divergence zero gives zero exactly, also with any second stress test by the one-slot Ward reduction. Thus the kernel of $Q$ is precisely the divergence-free vectors. At leading order the rank on any finite list of Maxwell-null traceless tests $Kv_i$ equals the dimension of the linear span of the functions $\mathrm{div}\,v_i$. For instance disjoint positive-time translates of the section 2 bump give arbitrarily large **fixed** rank at sufficiently small scales. This is a statement about local probes, without a mass-level count.

## Off-diagonal estimate

A mixed entry between a null test and a general test requires more than a bound by a product of their norms. Let
$$
 W_{ij,r}(x,y)=r^8\langle T_{ij}(rx)\theta(ry)\rangle,\qquad z=x-y,\quad n=z/|z|.
$$
The section 1 expansions, translation argument and tensor covariance apply. Each coefficient depends only on $z$, transforms tensorially under $O(4)$, and is divergence-free in the first index. To see the last property integrate against any smooth test supported off the diagonal, use conservation at every $r$, and compare coefficients. This argument also works without differentiated expansions.

Induct from degree zero through four. If the lower coefficients vanish, the current coefficient of order $k$ $W^{(k)}$ has degree $-8$ in $z$. Indeed set $y=0$, compare $W_r(\lambda z,0)=\lambda^{-8} W_{\lambda r}(z,0)$, divide by $u(r)^k$ and use $u(\lambda r)/u(r)\to1$. Symmetry and rotations fixing $n$ leave only
$$
 W^{(k)}_{ij}=|z|^{-8}\big[A_k n_i n_j +D_k(\delta_{ij}-n_i n_j)\big]
$$
where the superscript indexes the coefficient. Divergence gives $-5 A_k-3 D_k=0$. The trace gives $A_k+3 D_k=0$ below order four and $A_4+3 D_4=a$ at order four by section 1. Thus all the lower coefficients vanish and
$$
 W_{ij,r}=a\,u^4 |z|^{-8}
 \left(-\tfrac14 n_i n_j+\tfrac5{12}(\delta_{ij}-n_i n_j)\right)+O_K(u^5).
$$
In particular by one integration by parts,
$B_r(f,Kv)=O(u^4)$ and $B_r(Kv,f)=O(u^4)$ for fixed smooth separated reflected tests. A mere Cauchy–Schwarz estimate of order $u^2$ would allow cancellation at leading order.

## Uniform statement on each fixed finite-dimensional test space

For this paragraph use also the Maxwell limit of the full stress two-point function. On the target this is the all-marked $n=2,j=0$ case of [AllRadii.Laws.mixed](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/ScalingLimits.lean), supplied by the same MatchedRefinement.maxwellLimit. The [Maxwell reference](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/MaxwellReference.lean) uses [green, curvatureKernel, Wick pairing and stressValue](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/FreeFields.lean). Its overall stress sign cancels in the two-point form. Equivalently, take convergence to the kernel in section 4 as an explicit hypothesis. By expansion the error is $O(u)$ on each fixed finite space.

Let $V$ be any finite-dimensional space of the tests of section 4. Write $N=V\cap\operatorname{im} K$ and $Z=V\cap\{Kv:\mathrm{div}\,v=0\}$. Choose fixed complements $V=M\oplus N$ and $N=J\oplus Z$. Then:

* Both slots vanish exactly on $Z$ for all scales.
* On $M$, the real quadratic form has a positive definite limit $B_M$ (the subscript here denotes Maxwell). On $J$ its quotient by $u^4$ tends to the positive definite $aQ$ in vector coordinates, with error $O(u)$.
* The mixed blocks are $O(u^4)$. Therefore on $M\oplus J$, scaling the $J$ input by $u^{-2}$ in each slot gives a form converging in matrix norm to $B_M|_M\oplus aQ|_J$. The normalized cross blocks are $O(u^2)$.

In particular there are $0<c_V\le C_V<\infty$ and $r_V>0$ such that for $0<r<r_V$, $m\in M,\ j\in J,\ z_0\in Z$,
$$
 c_V(\|m\|^2+u^4\|j\|^2)\le
 \operatorname{Re} B_r(m+j+z_0,m+j+z_0)
 \le C_V(\|m\|^2+u^4\|j\|^2).
$$
The norm can be any fixed finite-dimensional norm. Empty summands are omitted. This holds even for coefficients varying with radius within the fixed space. Minimizing the real form over $m$ for fixed $j$ reduces the value by at most $O_V(u^8)\|j\|^2$, by the Schur complement with bounded inverse on $M$. Thus a Maxwell-visible correction within the space cannot remove the leading signal. No threshold uniform over growing test spaces is implied.
