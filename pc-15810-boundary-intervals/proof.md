# A uniformly gapped PEPS with a nonlocal boundary logarithm on growing rectangles

[Physics Commons PC-15810](https://openrsi.foundation/openrsi-physics/commons/p/PC-015810/)

## 1. Answer and metric

The implication from a gap to the stated uniform interval locality fails. This holds both for a single-site invertible tensor and on a nontrivial topological support. Both side lengths of the rectangles can tend to infinity. The metric matters.

Use the cyclic order of the dangling legs, with two successive legs at each corner. For $K_R=-\log(G_R/\operatorname{tr}G_R)$, $G_R=\Gamma_R^\dagger\Gamma_R$, allow an arbitrary scalar plus a sum of Hermitian operators on subsets $X$ of the boundary. In the sector case we allow compression of each such term to the sector, with its original local norm (the proof works also with the compressed norm). Define

$$
 B_R(k)=\max_{i\in\partial R}\sum_{X\ni i,\ \operatorname{diam}_{\partial R}(X)\ge k}\|\Phi_{R,X}\|.
$$

This is the intrinsic periodic distance used in [Pérez-García and Pérez-Hernández, Definition 5.3](https://arxiv.org/abs/2004.10516). An interval expansion with one term per interval of length $j$ of norm at most $C e^{-\lambda j}$ gives $B_R(k)\le C\sum_{j\ge k}j e^{-\lambda j}$, also with arbitrary scalar shifts. Several terms per interval can be grouped. We show a lower bound for **every** decomposition.

For a fixed tensor and the usual parent projectors on $2\times2$ squares we obtain a gap at least $5/44$ on every open rectangle with both sides at least two and every square torus of side at least three. Yet on $w\times h$ rectangles, $h\ge w\ge2$,

$$
 B_R(h-1)\ \ge\ \tfrac1{16} v a^w,\qquad v,a>0
$$

with fixed constants. Hence exponential locality fails on any such family with unbounded $h/w$, including $h=w^2$. Taking $h=2^{w^2}$ defeats every inverse power. At fixed width even a uniformly vanishing tail fails. The construction can be made arbitrarily close to the Bell-pair tensor. It has couplings among **all six** pairs of legs at each site.

## 2. A gap for the image projectors

Use four virtual signs per site, unnormalized pairs $\sum_{s=\pm1}|s,s\rangle$ and a physical copy of all four signs. Set

$$
 A|s_1,s_2,s_3,s_4\rangle =
 \exp\left(\frac{J}{2}\sum_{i<j}s_i s_j\right)|s_1,s_2,s_3,s_4\rangle ,
 \qquad e^{2J}=6/5,\quad t=\tanh J=1/11.
$$

For every region, distinct boundary labels have disjoint nonempty support in the physical basis. Thus the regional map is injective. The diagonal Gram entries $g_R(b)$ are the partition sums of ferromagnetic signs on the internal edges, with the dangling signs fixed to $b$. Each site supplies the six couplings $J$. Each internal sign has at most six neighbours.

First use the two-site terms $h_e=I-P_e$, where $P_e$ projects onto the two-site image. With the other six legs held fixed, the image is a line supported on the two matched configurations of the common edge. Its amplitudes are proportional to the square roots of the two conditional weights of this edge. This follows by writing the two copies of $A$ and summing their shared index. These lines for different controls are orthogonal.

Consequently all mismatch indicators commute with all the terms. Any sector with a mismatch has energy at least one. In the fully matched sector fix the dangling signs on the outside, if present. Write $\mu$ for the normalized internal Ising weights. The unitary $f\mapsto\sqrt{\mu}\,f$ from $L^2(\mu)$ to that sector intertwines conditional expectation over one edge with $P_e$. The bond Hamiltonian is the negative generator of rate-one single-edge heat baths. The chain is irreducible, so the kernel is the regional image, or just the PEPS line on a torus.

Here is a gap estimate. Use common clocks and common uniform variables to couple two copies. A change at one neighbour can change the probability of a plus sign by at most

$$
 \sup_H \tfrac12\left(\tanh(H+J)-\tanh(H-J)\right)=t .
$$

By telescoping, each update creates disagreement with probability at most $t$ times the number of disagreeing neighbours, and removes the previous disagreement at its own location. Thus the drift of the Hamming distance is at most $-(1-6t)$ times the distance. At time $u$ the expected distance contracts by $e^{-(1-6t)u}$. Apply this to the Lipschitz seminorm of a nonconstant eigenfunction of the semigroup. Its seminorm decays exactly by $e^{-\lambda u}$, giving $\lambda\ge1-6t$. This comparison uses the same general heat-bath strategy as the [edge-model gap estimates of Kang](https://raw.githubusercontent.com/d3741141-arch/m7-peps-gap-bounds/76ce65d692310e4f84e369baed511174b8ff6e61/paper/manuscript.pdf). We include the proof to specify the terms and constants.

For a unit square $F$ with four sites, its image lies in the range of $P_e$ tensored with the other sites for every internal edge. Its complement projector therefore dominates $\frac14\sum_{e\subset F}h_e$. Every edge occurs at least once and the bond ground space satisfies every square constraint by contraction. The square parent has the same ground space and a gap at least $(1-6t)/4=5/44$. This reasoning also works for any smaller positive $J$ with the corresponding bound.

## 3. The boundary obstruction

Choose the left and right outgoing signs $x,y$ of row $\lceil h/2\rceil$. Both arcs between them have length at least $h-1$. Fix all other dangling signs to plus, and let $p_{ij}$ be the four normalized weights proportional to $g_R(x=i,y=j)$. In this law the internal signs are summed out.

In the joint law of the two signs and the interior, condition on all signs outside the horizontal path from $x$ to $y$. Its $w+1$ signs form a nearest-neighbour chain with $w$ couplings $J$, with no chord. Given the preceding sign $s$, the next mean is $\tanh(H+Js)$. Here $|H|\le5J$ since each fixed neighbour contributes at most $J$ in absolute value and summing a suffix across one link supplies a field of magnitude at most $J$. Indeed the ratio of the two suffix weights lies between $e^{-2J}$ and $e^{2J}$ by termwise comparison. For the first sign the full field has magnitude at most $6J$.

The conditional variance of the first sign is at least $v=\operatorname{sech}^2(6J)$. The affine slope of each transition mean as a function of the preceding sign is at least

$$
 a=\tfrac12(\tanh(6J)-\tanh(4J))>0,
$$

because that slope decreases with $|H|$. Iterated conditioning multiplies the slopes. The conditional covariance is at least $v a^w$.

There is no cancellation when the conditioning is removed. Indeed, both conditional endpoint means increase weakly with every exterior sign by monotone heat-bath coupling. The exterior marginal is positively associated. For a self-contained justification, start from all minus, sweep deterministically through every free sign using fresh independent uniform variables, and choose plus if the uniform exceeds one minus the conditional plus probability. Every new sign is an increasing function of all uniforms used to date. Increasing functions of independent variables have nonnegative covariance, by the independent-copy identity in one variable followed by induction using total covariance. A full sweep has a strictly positive transition matrix and preserves the Gibbs law, so the limit and all marginals are associated. The same argument with two ordered exterior conditions proves the monotonicity just used. Total covariance gives $\operatorname{Cov}(x,y)\ge va^w$.

Put $D=p_{++}p_{--}$ and $E=p_{+-}p_{-+}$. Since $0<E\le D\le1$,

$$
 \log D-\log E\ \ge D-E=\operatorname{Cov}(x,y)/4\ \ge va^w/4.
$$

The left side is, up to sign, the mixed difference of four diagonal entries of $K_R$. Both normalizations cancel. Every term missing one endpoint contributes zero, even for nondiagonal operators. All remaining terms contribute at most four times their norm. This proves the claimed lower bound and rules out changing the interaction decomposition to repair it.

## 4. A nontrivial sector

Add an independent loop layer. Its local tensor copies four binary legs into physical registers when their sum is even and vanishes otherwise. It is invariant under the virtual product of four Pauli $Z$ matrices and isometric on the invariant space. For a connected region, internal bit assignments must have prescribed vertex parities. The incidence matrix over the two-element field has rank $|V|-1$ by a spanning tree, so there are $2^{|E_{\rm int}|-|V|+1}$ solutions for each even boundary assignment, and zero for odd. The loop Gram is this constant times the even-sector projector $(I+Z^{\otimes|\partial R|})/2$, an MPO of bond dimension two.

On a square the image projector $Q_F$ imposes even vertex parities, matching copies of internal bits and invariance under simultaneously flipping both copies of each edge around the square. These conditions suffice because the two internal assignments for each admissible boundary differ by exactly that flip. All these constraints commute on overlapping squares. The loop parent thus has gap at least one. On a torus the binary cycle space modulo plaquette boundaries has dimension two (the only face relation is their full sum), giving four independent ground states. This is the usual loop realization of the finite-group construction in [Schuch, Cirac and Pérez-García](https://arxiv.org/abs/1001.3807).

Write $P_F$ for the first layer's square image projector. The stacked square parent term obeys

$$
 I-P_F\otimes Q_F\ \ge\ \tfrac12\big((I-P_F)\otimes I+I\otimes(I-Q_F)\big).
$$

Both Hamiltonians have the same kernel, the tensor product of the layer ground spaces, so the stacked gap is at least $5/88$. Its normalized boundary Gram is the tensor product of the first Gram normalized and the loop projector divided by its rank. The logarithm on support equals the first logarithm there up to a scalar. In all four boundary tests keep the loop legs in their all-zero product vector. Their common admissibility preserves the cancellation and the same norm bound, even after compression.

## 5. A sharp shape check and scope

As a control keep only the opposite-leg couplings $J$ at each site, both horizontal and vertical. The gap proof still applies. Each row contributes a factor proportional to $1+t^w xy$ by multiplying the two-state transition matrices with eigenvalues $1,t$. A column contributes the same expression with $w$ replaced by $h$. The logarithm has exactly the corresponding pair terms with coefficient $-\operatorname{arctanh}(t^w)$ or $-\operatorname{arctanh}(t^h)$, up to scalars. Each port belongs to one pair. On families of bounded aspect ratio, the shorter arc has at most $w+h$ steps, so these coefficients are exponentially small in arc length. Even if one sums all terms assigned to the same interval the extra factor is at most its length. For unbounded aspect ratios the mixed difference obstructs exponential decay just as above. Thus bounded aspect ratio is exactly the dividing condition for this control family.

The question in [PC-15810](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15810) is an equivalence uniform in region size. Rectangles suffice to refute it in the stated interval sense. The example does not decide necessity on squares alone, for a metric through the bulk, for an infinite straight cut or after optimizing the tensor gauge. It concerns the given Gram logarithm. It does not challenge the sufficient approximate-factorization results in [Kastoryano, Lucia and Pérez-García](https://arxiv.org/abs/1709.07691) or the additional compatibility hypotheses of [Theorem 5.7](https://arxiv.org/abs/2004.10516).

[Conjecture 1 of Cirac, Garre-Rubio and Pérez-García](https://arxiv.org/abs/1903.09439) and [Remark 5.16](https://arxiv.org/abs/2307.12552) motivate the question. [#331](https://github.com/OpenRSI-Foundation/physics-commons/issues/331) addresses clustering on cylinders. Our earlier [#2326](https://github.com/OpenRSI-Foundation/physics-commons/issues/2326) used a mixed difference and a circuit with a local kernel. Here the regional-image gap, single-site invertibility, the shape dependence and the topological extension are proved together. Related [#4806](https://github.com/OpenRSI-Foundation/physics-commons/issues/4806) and [#6574](https://github.com/OpenRSI-Foundation/physics-commons/issues/6574) study sufficient conditions for factorization. [#610](https://github.com/OpenRSI-Foundation/physics-commons/issues/610) considers screening and a different trace-norm test on inner balls, including crossed chains. The control in Section 5 tests the intrinsic interaction tail of the logarithm.
