# Pointwise spectral flow and a sharp state-preparation exponent

Denis Titov (Independent researcher) · PC-2703

## 1. Claims and conventions

Take finite boxes of side at most $L$ in $\mathbb Z^D$ with $n$ sites, lattice distance, finite fixed local dimension and uniformly bounded one-site terms. Assume a differentiable path on $[0,1]$ with the same bounds on its derivative, two-site norms at most $J(1+d)^{-\alpha}$, unique ground ray and uniform gap $\gamma>0$. Couplings and onsite terms may depend on the box. In this note $\alpha>2D$. Constants can depend on the displayed uniform parameters. If only pair terms are allowed, assign each onsite field in the examples to an incident nearest-neighbor edge tensored with identity on its neighbor. The number of fields per edge is bounded. Distances can equally be measured with the max norm.

**Theorem 1.** There is an exact unit-time ground-ray transport with Hermitian generator $G(s)=\sum_Z G_Z(s)$ satisfying, for any prescribed finite $p\ge0$,
$$
 \|G(s)\|_{\alpha,p}:=\sup_{x,y}(1+d(x,y))^\alpha
       \sum_{Z\ni x,y}|Z|^p\|G_Z(s)\|\le C_p .                 \tag{1}
$$
One may choose the decomposition for the requested $p$. Include $x=y$. The induced automorphisms obey power-law Lieb–Robinson bounds. The theorem is volume-uniform and applies throughout the requested $\alpha>2D+2$ interval. For compatible restrictions see Section 5.

**Theorem 2.** In the operational local-unitary convention of the [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2703), bounded depth and sublinear gate diameters suffice. More precisely,

* The whole transport unitary admits an operator-norm approximation with error $O(nR^{D-\alpha})+O(L^{-N})$, gate diameter $O_N(R\log(2L))$ and depth at most $3^D$.
* For transport of the **state** alone the error in vector norm up to phase is at most
$$
 C\sqrt{n}\, R^{D/2-\alpha}+O_N(L^{-N}),                       \tag{2}
$$
with depth at most $3^D$ and gate diameter $O_N(R\log^3(2L))$. Here $1\le R\le L$ can be dyadic, and $N$ is arbitrary. The construction is existential and can use the exact ground states along the path.
* For cubes the infimum of sufficient gate-diameter powers for vanishing state error uniformly over these paths is
$$
                      \kappa_*=\frac{D}{2\alpha-D}.
$$
More sharply, for a positive gate-diameter budget $b_L$, a uniform vanishing-error guarantee at fixed depth is possible **if and only if** $b_L/L^{\kappa_*}\to\infty$. This concerns arbitrary gates on sets of the specified diameter, with product input in the lower example. It is **not** an optimal threshold assertion about $\alpha$.

* In both upper bounds one can remove **all** displayed logarithmic factors in the gate diameters whenever $R\ge L^\epsilon$ for any fixed $\epsilon>0$. Constants then also depend on $\epsilon$. This refinement is used at the critical scale.

See [the variance lemma](variance.md), [the state approximation](state.md), [circuits and the obstruction](circuits.md), and [the critical-scale refinement](critical.md). Without the sharper state estimate, the first bullet already gives locality on sublinear scales by taking $D/(\alpha-D)<\kappa<1$ and $R\simeq L^\kappa$.

[Lower tests](slow.md) rule out a universally faster pointwise exponent than $\alpha$, and rule out both exact transport with uniformly summable power-law influences and sublinear bounded-depth circuit preparation for arbitrary paths at $\alpha\le D$. The interval $D<\alpha\le2D$ remains unresolved for general sufficiency.

Theorems 1 and 2 give a sufficient exponent $2D$ for the well-defined two operational questions. All invariants unchanged under this notion of local-unitary equivalence agree. For an onsite unitary protecting group one must impose the **same symmetry throughout**, as noted in [QingyunQian's challenge #2184](https://github.com/OpenRSI-Foundation/physics-commons/issues/2184). When it is imposed all gates can preserve it. A symmetry label need not survive a path allowed to break that symmetry. We make no assertion about arbitrary labels defined only for a narrower class of equivalences, or a circuit of strictly fixed range independent of $L$.

## 2. A finite-order propagation estimate

For static two-body $K,A$ with the same power envelope (no gap needed), put $f(S)=\tau_t^S(A)=e^{itS}Ae^{-itS}$. We construct an interaction for $f(K)$ bounded in (1) by $C(1+|t|)^M$. Constants are uniform over Hamiltonians satisfying the envelope and linear in the envelope constant of $A$.

Here and below a support can be disconnected. Regard a decomposition as a list, with sums/integrals over labels and the triangle inequality before grouping equal supports. For any pair of interactions in (1),
$$
 \|[B,C]\|_{\alpha,p}\le C_{\alpha,p,D}
       \|B\|_{\alpha,p+1}\|C\|_{\alpha,p+1}.                   \tag{3}
$$
Keep only overlapping terms and take their union. If both marks belong to one term, summing over a site of overlap costs its cardinality. If they lie in different terms, sum over the overlap site $z$ using $\sum_z F(x,z)F(z,y)\le C F(x,y)$ for $F=(1+d)^{-\alpha}$. This follows by splitting at half the distance and using $\alpha>D$. Also $|X\cup Y|^p\le 2^p |X|^p |Y|^p$. The argument applies without change to the lattice of cells below.

For dyadic $r\ge1$ let $K_r$ keep distances at most $r$. Choose a positive integer
$$
                 m(\alpha-2D) > (p+1)D+\alpha.                \tag{4}
$$
Use the polynomial of order $m-1$ at $K_r$, evaluated at $K$,
$$
 J_r=\sum_{j=0}^{m-1}\frac{1}{j!}D^jf(K_r)[(K-K_r)^{\times j}].
$$
There is no small-operator-norm assumption. In a finite box this is exact for $r$ past the diameter. Write $W=K_{2r}-K_r$, $S=K_r+uW$. Differentiating the polynomial based at $S$ cancels consecutive orders exactly, leaving
$$
 J_{2r}-J_r=\frac{1}{(m-1)!}\int_0^1
 D^mf(S)[W,(K-S)^{\times(m-1)}]\,du .                         \tag{5}
$$
The derivative is a sum over permutations of time simplex integrals of nested commutators of $m$ copies of the indicated directions evolved under $S$ at times between zero and $t$, applied to $\tau^S_t(A)$, with factors $i$. Indeed $e^{itS}e^{-it(S+B)}$ solves the interaction-picture equation with generator $\tau^S_t(B)$. Expand conjugation by it and take the multilinear coefficient. Earliest times act outermost for $t>0$. Absolute time volume after permutations is $|t|^m$.

## 3. Estimates at the cell scale

Partition into cubes of side $r$. The coarse version of (1) uses cell marks, cell distances and the number of occupied cells. For bare $A$ this norm at any fixed weight is $O(r^D)$ by the incident sum for nearby cells. Between cells at distance $l\ge 2$ in max norm, site counting gives $C r^{2D-\alpha}(1+l)^{-\alpha}$. For either direction in (5) the bound in the entire coarse norm is $C r^{2D-\alpha}$, including nearby cells, by the incident tail $C r^{D-\alpha}$ per site.

Evolving each such interaction for time $|u'|\le |t|$ under $S$ multiplies these bounds by only a polynomial in $1+|t|$. Here are details of the localization used for that claim. For a range-$2r$ generator with
$\sup_x\sum_{Z\ni x}|Z|\|S_Z\|\le g$ the commutator of an evolved $O_X$ with $B_Y$ has norm at most
$$
 C\|O_X\|\|B_Y\|\, |X|\exp(v|t|-d(X,Y)/(2r)).                 \tag{6}
$$
One proof iterates the integral commutator inequality for the supremum over unit observables on $X$. Its initial term is $2\|B_Y\|\mathbf1_{X\cap Y\ne\varnothing}$ and its integral term sums the same supremum on $Z$ with coefficients $2\|S_Z\|$ over $Z$ meeting $X$. The inequality follows by the Jacobi identity and removing the homogeneous commutator by unitary conjugation. The $k$th path sum is at most $|X|(2g)^k$ before time integration and paths have length at least $d(X,Y)/(2r)$. Insert $e^{k-d/(2r)}$ and sum. The time-dependent version with uniform bounds follows as well.

For each bare term use normalized partial traces (Haar averages outside a region) onto successive unions of $q$-cell neighborhoods of its one or two original cells. Keep the $q=0$ projection and the successive differences. By (6), using the **entire complement** for $Y$, their norms relative to the original norm are at most
$$
 C\min(1,\exp(v|t|-cq)),\qquad q=0,1,\ldots .
$$
The original support has at most two **sites**. Each shell occupies at most $C(1+q)^D$ cells. For any two target cells choose original marked cells within $q$ of them, allowing repetition. Summing over their choices costs $C(1+q)^{2D}$ and reinstating the distance weight costs $C(1+q)^\alpha$. Thus for any fixed cell-cardinality weight the shell sum grows polynomially, by splitting at $q=O(1+|t|)$. In particular we never fill the segment between distant endpoints.

Apply (3) on cells $m$ times, starting at weight $p+m$. Passing back to sites costs $C r^{pD+\alpha}$. This proves
$$
 \|J_{2r}-J_r\|_{\alpha,p}
 \le C(1+|t|)^M r^{(p+1)D+\alpha+m(2D-\alpha)} .              \tag{7}
$$
$J_1$ satisfies the polynomial bound by the same argument with unit cells and orders $0,\ldots,m-1$. Sum (7) over dyadic scales using (4). This is an absolute estimate on the list of terms **after** the algebraic cancellation (5).

A useful support refinement holds when $K,A$ already have range at most a dyadic $R$. The expansion stops at $J_R$. A term obtained from shells up to $Q$ has diameter at most $C_m R(1+Q)$, since each bare edge has length at most $R$, the shell scale is at most $R$, and nonzero iterated commutators join overlapping sets. For $Q\ge C(1+|t|)$ the discarded part of the list has norm (1) at most $C(1+|t|)^M e^{-c'Q}$ after increasing $C$ in the lower bound on $Q$. Indeed for at least one shell the exponentially decaying part applies and absorbs its polynomial weight. The other shells and the dyadic sum obey the previous bounds.

## 4. Filtering and flow

Take $v$ real, even and Schwartz with $\int v=1$ and transform supported strictly inside $(-\gamma,\gamma)$. Set
$$
 w(t)=-\operatorname{sgn}(t)\int_{|t|}^\infty v(u)\,du,\qquad
 G(s)=\int_{\mathbb R} w(t)\tau_t^{H(s)}(\dot H(s))\,dt .
$$
With transform $\int e^{it\omega}w(t)\,dt$ the identity $w'=v-\delta_0$ gives $-i/\omega$ for $|\omega|\ge\gamma$. For the stronger cutoff below choose $|w(t)|\le C e^{-c\sqrt{|t|}}$. For instance take $\widehat v$ the normalized compact bump $\exp[-1/(1-(\omega/a)^2)]$ inside $|\omega|<a<\gamma$, zero elsewhere. At distance $h$ from an endpoint a complex circle of radius $c_0h$ gives derivative bounds $C k!(c_0 h)^{-k}e^{-c_1/h}\le C^{k+1}(k!)^2$ by Cauchy's formula, with the interior covered by the same bounds. Integration by parts $k\sim c\sqrt{|t|}$ times proves the claim, also after the tail integral with reduced $c$.

The polynomial estimate proves (1) by integration. For $P=|\Omega\rangle\langle\Omega|$, the off-diagonal eigenbasis formula for $\dot P$ is $-\dot H_{j0}/(E_j-E_0)$ in position $j0$, so $\dot P=-i[G,P]$. Thus $iU'=GU$, $U(0)=1$ transports the projector exactly. In (6)'s commutator iteration for $G$ use instead the pair kernel from (1) and its convolution bound. For disjoint $X,Y$ this gives $C(e^{C|s-s'|}-1)\|O_X\|\|B_Y\|\sum_{x\in X,y\in Y} F(x,y)$. This is a statement about local observables as well as a decomposition of the generator.

## 5. Volume and symmetry qualifications

A changing sequence of unrelated boxes need not have an infinite-volume limit. For restrictions of one fixed interaction and derivative the constructed generators converge on local terms in the following sense. For each finite support take termwise limits of the shell list. At fixed scale, times and shell indices the finite-range dynamics on each original local term converge in norm by (6) and a boundary Duhamel sum. The conditional expectations converge, since on a fixed finite region they are contractive and consistent with identity extension. With bounded scale and shell indices, bare labels for a fixed output support lie in a fixed finite region (use the declared support, without stripping identities). The time, scale and shell tails tend uniformly to zero by Sections 3–4. For supports meeting a fixed site and extending beyond distance $b$, the remaining incident tail is bounded by $C(1+b)^{D-\alpha}$ from (1). Thus on each fixed site the incident difference tends to zero in integrated norm. Applying Duhamel to local observables and the summable flow commutator bound proves convergence of the automorphisms and their inverses, intertwining corresponding limits of the ground states.

For an onsite unitary symmetry take the compact closure of its image in each finite box. Average the Hamiltonian terms and derivative termwise if necessary. The unique ground projector is invariant. The projections, commutators and filtering preserve invariance, with group averaging on individual terms also possible. State-specific averaging is justified separately in [state.md](state.md).

See [log.md](log.md) for comparison with earlier lossless propagation results. In particular, the qualitative existence above $2D$ is not claimed as new.
