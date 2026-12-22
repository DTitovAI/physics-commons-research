# Driven nonlinear optical arrays at prescribed power

Denis Titov · Independent researcher

[PC-1213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1213) asks for a real-space nonlinear invariant and evolution predicting protected boundary modes. Here the evolution consists of **actual optical steps**. A mode returns to a specified phase after a period. It can change its intensity pattern during that period. We treat conservative arrays, with a nonlinear exterior gap. No bound of the form “nonlinear derivative smaller than the linear gap” is used.

1. This file gives a fixed-setting result for two quasienergies of a chiral drive. Its proof uses an odd map in finite dimension and a taper of the optical amplitude. Gates may be nonsmooth away from zero.
2. [The setting loop](loop.md) removes the chiral assumption for smooth layered drives, giving a signed count over an entire loop. It includes drives with identical final bulk maps and different boundary indices.
3. [Examples and failure tests](examples.md) include strong phase shifts, power redistribution, loss of the exterior estimate and a check of which boundary modifications preserve the index.

## 1. Geometry, evolution and bulk data

Use complex square-summable amplitudes on a line or half-line, with finitely many channels per cell. Power is squared norm. More generally the proof of Sections 2–4 works on any subset of $\mathbb Z^d$ with bounded cell dimension. Split the channels into $+$ and $-$ at each cell, let $\Gamma$ be $+1,-1$ on them, and $P_\tau$ the output projection of sign $\tau$. Let $F$ be an invertible, norm-preserving, phase-equivariant half-step with $F(0)=0$. Both directions have bounded propagation radius and are Lipschitz on bounded balls. This includes a bounded number of layers of disjoint local reversible optical transformations. Let $F$ be complex differentiable at zero in the Fréchet sense, with unitary derivative $V$. Use the evolution
$$
 u\longmapsto F(u)\longmapsto U(u)=\Gamma F^{-1}\Gamma F(u).          \tag{1}
$$
Iterations of $U$ describe propagation over successive periods. The inverse appears in the physical definition of the second half. A different second half need not have this symmetry.

Fix input chirality $\sigma$, output test $\tau$, and amplitude bound $R>0$. On the input space $X=P_\sigma\mathcal H$ with output $Y=P_\tau\mathcal H$ set
$$
 B_t(x)=P_\tau F(tx)/t\quad(0<t\le R),\qquad B_0(x)=A x,\qquad A=P_\tau V|_X. \tag{2}
$$
At a unit-vector zero for $t>0$ all half-step output has chirality $-\tau$. Thus $U(tx)=-\sigma\tau\,tx$ by phase equivariance. These are exact quasiphases $0$ and $\pi$ for $\tau=-\sigma$ and $\tau=\sigma$ respectively. Norm is conserved throughout. For a fixed norm-one input only those projected zeros are being counted.

Assume $A$ Fredholm. Let $m=\dim_\mathbb C\ker A-\dim_\mathbb C\ker A^*$. Require the **exterior gap**
$$
 \|B_t(x)\|\ge\gamma\|x\|
 \quad(0\le t\le R,\ \|x\|\le1,\ x|_K=0)                        \tag{3}
$$
for a finite core $K$ and some $\gamma>0$. This tests inputs outside the core and retains the whole output. Testing only unit vectors for every smaller amplitude suffices by scaling. The invariant at this power is the Fredholm index on the domain where this exterior test holds. Failure of the test makes the conclusion unavailable. It does not itself say that the actual index changed. Section 2 supplies a local certificate.

For two line bulks with invertible linear test blocks $A_\pm$ on the whole line, glued outside a finite region, this integer is the **bulk difference**
$$
               m=\mathrm{ind}(P_R A_+P_R)-\mathrm{ind}(P_R A_-P_R), \tag{4}
$$
where $P_R$ here denotes the right half-space and compressions act between the appropriate half-spaces. For a half-chain just use the first term. Use equal cell spaces on either side of the cut and no extra unmatched channels. Indeed the cross-cut terms have finite rank. Each pair of complementary compressions has total index zero and the joined block is a finite-rank modification of a direct sum. It is enough to test (3) in the two infinite bulks with the same constants, taking $K$ large enough that the two input tails have disjoint output halos. No spatial periodicity is required. In the periodic linear limit the half-chain index is minus the winding of the block determinant in the convention that the right shift has symbol $z$. To see this, the compression of each continuous invertible matrix loop is Fredholm by multiplication with its inverse modulo compact terms (approximate by Laurent polynomials). Deform the loop through invertibles to a diagonal with one monomial of exponent the determinant winding and remaining entries one, and count the defect of the unilateral shift. This is the usual linear chiral half-step index, with the block specified by (2).

**Fixed-setting theorem.** If $m>0$, at every power $0<t^2\le R^2$ there are at least $m$ mutually orthogonal input rays of the specified chirality and quasiphase. Any $m-1$ complex homogeneous linear constraints may be imposed to find one such ray. The profiles are exponentially localized at the core, uniformly in power. This is robust under continuous deformations preserving the hypotheses and block index, including finite core changes preserving the evolution class. Orthogonality refers to the inputs, and no assertion about superposition or linear stability is made.

## 2. An exterior test on finite windows

Use propagation radius $a\ge1$ in the max metric. On unit balls let $L$ bound the Lipschitz constants of (2), uniformly including zero. Each output row depends on the radius-$a$ neighborhood. For $x$ of norm at most one, zeroing all inputs outside this neighborhood before evaluating that row gives the same value. These facts also hold for a row-dependent choice of $t$. The resulting map $G$ has a uniform Lipschitz bound $L_*=L(2a+1)^{d/2}$ by bounded overlap.

For a cube restriction $D_j$ (zero outside $j+[0,l-1]^d$, $l>2a$), compare $G(D_j x)$ to $D_jG(x)$. They agree except within $a$ of the boundary. In their difference inside the cube only missing exterior inputs within $a$ can matter, and outside only retained inputs within $a$ can matter. By the Lipschitz bound applied to those strips,
$$
 \Big(\sum_j\|G(D_j x)-D_jG(x)\|^2\Big)^{1/2}
 \le 2L_*[(l+2a)^d-(l-2a)^d]^{1/2}\|x\|.                     \tag{5}
$$
For example, for the inside difference first replace the whole missing exterior by its boundary strip, since the other missing sites have no effect on inside outputs. For the outside difference compare the retained strip to zero. Each input belongs to at most the displayed shell volume of strips. This proof works on subsets with missing sites.

Let $\eta_l$ be a common lower bound for $\|B_t(y)\|/\|y\|$ on nonzero inputs of norm at most one supported in any one such cube outside $K$ (allow portions of a cube meeting $K$, setting the inputs there to zero). Keep the output halo. Since $\sum_j\|D_j x\|^2=l^d\|x\|^2$, (5) certifies (3) with
$$
 \gamma=\eta_l-\delta_l,\qquad
 \delta_l=2L_*\sqrt{(1+2a/l)^d-(1-2a/l)^d},                  \tag{6}
$$
whenever positive. Conversely (3) implies $\eta_l\ge\gamma$ for the true local infimum. Hence some finite window size works whenever a uniform exterior gap holds. Finitely many patterns and polynomial gate descriptions permit exact compact tests by real quantifier elimination, with a normalized input and amplitude in $[0,R]$. For arbitrary disorder a uniform certificate over the possible windows is still required. Finitely sampling the array cannot establish it.

## 3. Solving a tapered problem

Fix a desired $t\in(0,R]$. Write $G_n(x)_i=(B_{s_i}(x))_i$ for the projection row at site $i$, with $s_i=t$ on a growing cube of radius $n$ containing $K$, decreasing linearly to zero at radius $2n$, and zero farther out. This is an auxiliary equation. It does not modify (1).

For large $n$ the $G_n$ obey the same exterior estimate with $\gamma/2$. To prove it, choose a single $l$ with $\delta_l<\gamma/4$. On a cube and its output halo the parameters differ by at most $R(l+2a)/n$. For $\|y\|\le1$ the difference between two normalized maps satisfies
$$
 \|B_s(y)-B_{s'}(y)\|\le\omega(|s-s'|)\|y\|,\qquad\omega(h)\to0.
$$
Indeed scale the norm of $y$ into $s,s'$. Continuity in amplitude on the unit sphere is uniform near zero by Fréchet differentiability, and away from zero by the Lipschitz bound. Apply this estimate row by row to neighborhood-restricted inputs. The loss from freezing any cube is at most $(2a+1)^{d/2}\omega(R(l+2a)/n)$ in the ratio. It is below $\gamma/4$ for large $n$. Equation (5) now gives the promised bound. An abrupt truncation lacks this argument.

Choose any complex linear map $C:X\to\mathbb C^{m-1}$ of bounded functionals and put $T=(A,C)$. Its Fredholm index is one. Choose a finite-dimensional complex output space $W\subset Y\oplus\mathbb C^{m-1}$ containing all changed rows of $(G_n,C)-T$ and spanning the quotient by $\operatorname{ran}T$. Then $E=T^{-1}W$ has complex dimension $\dim W+1$ by rank-nullity on the finite intersection of $W$ with the range. On its unit sphere the map $(G_n,C)$ takes values in $W$, is continuous and is odd. It vanishes somewhere by Borsuk–Ulam, since the sphere has real dimension $2\dim W+1$ and the target has dimension $2\dim W$. This argument uses no regularity of the zero set.

## 4. A uniform tail bound and passage to the true dynamics

For one of those unit zeros $x_n$ let $K_p$ denote the radius-$p$ neighborhood of the core. Let $v$ be $x_n$ cut to the complement of $K_p$. Then $G_n(v)$ vanishes at distances $>p+a$ from $K$, where the input neighborhoods are unchanged. For outputs at distance $\le p+a$ only retained inputs in $K_{p+2a}\setminus K_p$ can matter. With $b_p=\|1_{K_p^c} x_n\|$ this gives
$$
 (\gamma/2)b_p\le L_*\sqrt{b_p^2-b_{p+2a}^2}.
$$
Hence $b_{p+2a}^2\le(1-\gamma^2/(4L_*^2))b_p^2$. Tail compactness and a diagonal subsequence give strong convergence to a unit vector. Each row eventually has the correct amplitude, so the limit solves (2) and the prescribed constraints. The same geometric bound applies to actual zeros and the intervening local steps preserve exponential localization. To get the orthogonal family take the previous inputs as constraints successively, filling any spare slots with zeros. The index remains constant under norm-continuous Fredholm deformations. The exterior inequality persists for sufficiently small changes in the normalized exterior map. This proves the theorem.
