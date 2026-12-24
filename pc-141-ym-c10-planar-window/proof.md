# A narrower enclosure for the four-dimensional Wilson plaquette at growing rank

**Partial result for [YM-C10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C10/), PC-141.**

## 1. Claim and inputs

On periodic hypercubes of side $L$ take Haar $U(N)$ links, adjoint on reversal, and density proportional to $\exp(N\beta \mathcal A)$, where $\mathcal A=\sum_p\operatorname{Re}\operatorname{Tr}P_p$ counts each unoriented elementary square once, $\beta=10$ and $\operatorname{Tr}$ is ordinary trace. Write $\operatorname{tr}=\operatorname{Tr}/N$. For one oriented plaquette set

$$
 C=\operatorname{Re} P=(P+P^*)/2,\quad S=\operatorname{Im} P=(P-P^*)/(2i),
 \qquad x=\operatorname{tr}C,\quad y=\operatorname{tr}S,\quad u=\mathbb E x .
$$

Conjugation symmetry gives $\mathbb E y=0$. The expectation is independent of the chosen plaquette by symmetry. Denote by $S_N$ all accumulation values of $u$ along $L\to\infty$ at this $N$.

**Claim.** Every subsequential limit of $u$ with both $L,N\to\infty$, in any relation, lies in

$$
 [0.9685,\ 0.9755].
$$

In particular $\limsup_{N\to\infty}\sup_{z\in S_N}|z-0.9720|\le0.0035$. The center is just the midpoint. The interval has positive width. Uniqueness, a planar value and the Yang–Mills mass gap remain open here.

**Dependency.** I use Huai-Ming Yu's [#4702](https://github.com/OpenRSI-Foundation/physics-commons/issues/4702), specifically the [pinned proof](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C10/proof.md), §§1–7. The input needed is that on any fixed finite list of plaquettes, with probability tending to one, $l=0.949\le x\le m=0.9757$, $C\ge z_0 I$ for $z_0=0.73$, and $y\to0$ in probability. This is a mathematical input from a community proof, subject to review. I use no product factorization. Yu's final mean interval was $[0.9662,0.9757]$.

The [upper calculation](upper.md) extends Yu's §5 stencil from 32 to 112 edges and changes the test. The [lower calculation](lower.md) applies two time-dependent integration identities to the undifferentiated term of Yu's §8 cut argument and estimates the other terms as products of short loop traces. The variance step below follows Yu's §8.4. The cut and stencil documents give independent details of the new bounds. Their finite arithmetic is collected in [certificate.py](certificate.py).

## 2. Passing from the local tests to a mean inequality

From [upper.md](upper.md), for any subsequential limiting joint law of the local measurements,

$$
 l\le x\le b=0.9755,\qquad
 v=\operatorname{tr}(C-xI)^2=h-f_x,\quad h=1-x^2,\quad f_x=\operatorname{tr}S^2,
$$

where limiting notation stands for limits of scalar moments. The limiting pairings of $\beta V$ with $S$ and $S(C-xI)$ are $x$ and $v-h/2$, and its squared norm is at most $B=19.87$. Use the linear combination $S(1+3(C-xI))$. Its pairing is at least $x-3h/2>0$. Since $\operatorname{tr} S^2(C-xI)\le-(z_0+l)v$ and $\operatorname{tr}S^2(C-xI)^2\le(1-z_0^2)v$, its squared norm is at most $f_x-\eta v$, with $\eta=5.86$. Thus

$$
 (1+\eta) f_x\ \ge\ \eta h + (x-3h/2)^2/B .
$$

These tests take the scalar coefficients after the pairings have been evaluated. All moments involved are bounded. The chord bound $x^2\le(l+b)x-lb$ and Jensen's inequality for the square of the positive convex function $x-3(1-x^2)/2$ give the following bound on limiting expectations, with $u$ now denoting a subsequential mean limit and $q$ the corresponding limit of $u-\beta\mathbb E f_x$.

$$
 q\le Q(u)=u-\frac{10}{1+\eta}
 \left(\eta[1-(l+b)u+lb]+\frac{[u-3(1-u^2)/2]^2}{B}\right).
$$

## 3. Elimination

Extract further subsequences of the bounded scalar correlations if needed. [Lower.md](lower.md) gives a real $r$ satisfying

$$
 A_0=4u-2r\ge0,\quad q\ge0,\quad r\le q,\quad
 r^2\le A_0(q-r),\quad (4u-r)^2\le q(32.005+r).
$$

Suppose $l\le u\le U=0.9685$. The derivative of the squared term in $Q$ before division by $B$ is at most 8, so $Q'>16$ and $q\le Q(U)<0.384$. If $r\ge R=0.347$, the site inequality implies $R^2\le (4U-2R)(0.384-R)$, which fails by $0.002749$. Hence $r<R$. The bond inequality implies

$$
 (4u-R)^2-Q(u)(32.005+R)\le0.
$$

The left side decreases on this interval, and even replacing $Q(U)$ by $0.384$ at the endpoint leaves $0.016561>0$. This proves the exclusion. For any choice of accumulation values at increasing ranks, approximate each by a side $L\ge N$ within $1/N$ to obtain the assertion about $S_N$. No simultaneous choice over all plaquettes of a growing torus is needed.
