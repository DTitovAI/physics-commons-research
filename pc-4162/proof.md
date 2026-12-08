# A periodic-box atom with a diffuse pure-state law in a frustrated mixed-spin model

**Denis Titov (DTitovAI) · [PC-4162](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4162)**

## 1. Claim and scope

The quantifier is existence in the class in the catalogue. At inverse temperature $1$ there is a finite-range Ising model on $\mathbb Z^3$ with independent stationary disorder, connected interaction hypergraph, frustration of positive density and no global spin reversal, for which the following hold almost surely in the bonds $J$.

* Along periodic cubes of side $2^k-1$, the Gibbs states have a local limit $\Gamma_J$. The conditional metastate $\kappa_J=\delta_{\Gamma_J}$ is translation and coupling covariant. Its atom has an atomless pure-state decomposition. All finite-cluster overlaps of independent pure draws are constant for almost every pair. The one-site pair overlap is zero and the self-overlap exceeds $9/16$.
* For every positive summable weighting of all cluster shapes this gives type **Ib** in the terminology of [Read, Secs. VI B and VI C, especially Table I](https://arxiv.org/pdf/2406.13071). Thus both existence questions have affirmative answers.
* For comparison, along periodic cubes of either side $2^k$ or $2^k+1$ with the same disorder the limit is a single pure state. In particular both outcomes occur even if only odd sides are used.

Here and below an atom refers to the conditional probability on Gibbs states given the disorder. No single realization has positive mass under the Gaussian disorder law.

There are two important restrictions. The bonds have a positive bias and only two shapes and their translates have random couplings. The interactions admit an exact infinite group of spatially varying spin signs. The example does not address centered Edwards–Anderson disorder, generic perturbations on every finite subset, or a definition that identifies pure states modulo all such symmetries. The catalogue excludes the uniform spin flip, which our model breaks. No inference about a physical equilibration time is needed for the specified definition of dynamically frozen (DF).

## 2. Hamiltonian, relations and finite repairs

Write $s_i=(-1)^{u_i}$ with bits $u_i$. Write $x,y,z$ for the three forward shifts, so $(xu)_i=u_{i+e_1}$. Put
$$
 P=1+x+y,\qquad Q=1+x+x^2+z,\qquad (a,b)=(Pu,Qu)
$$
over $\mathbb F_2$. Use the formal Hamiltonian
$$
 H_J=-\sum_i\left[J_{i,A}(-1)^{a_i}+J_{i,B}(-1)^{b_i}\right].
$$
All displayed couplings are independent $N(5,1)$, with the second parameter the variance. All other shapes have zero coupling. The interactions have orders three and four, link all coordinate directions and satisfy the moment condition. Uniform spin reversal changes every $A$ sign. The identity $Qa=Pb$ says that at each translate seven check signs multiply to $+1$. Their preferred signs have product $-1$ with strictly positive probability, hence positive spatial density by ergodicity. This supplies frustrated finite sets even though the disorder is strongly biased.

A **defect** means a check bit equal to one, measured relative to the all-plus configuration even at negative bonds. Join distinct check labels that occur in the same translated relation $Qa+Pb=0$. The degree is at most $D=4\cdot6=24$ and coordinate steps have sup norm at most two. In a defect set each connected component separately satisfies the relation. The same statement applies within each color when taking a component of the union of two defect sets: a relation cannot see two different components.

**Finite repair lemma.** Every finitely supported pair satisfying the relation comes from exactly one finitely supported spin-bit field. Indeed identify finite fields with Laurent polynomials using $i\mapsto x^{-i_1}y^{-i_2}z^{-i_3}$. The shift convention then gives multiplication by the indicated variables. The polynomials $P,Q$ are coprime in this unique factorization domain (eliminating $y$ with $P$ leaves $Q$ nonzero). Thus $P$ divides $a$, and $a=Pu$, $b=Qu$, uniquely. For nonzero $u$, in each coordinate the minimum site index of $a$ equals the minimum of $u$ minus the largest offset of $P$ in that coordinate, and the maximum equals the maximum of $u$. The extreme coefficient is a product in a domain, so cannot cancel. In particular:

1. The flip field $u$ lies in the coordinate box of the defect locations. Its diameter in sup norm is at most $2(n-1)$ for a connected set of size $n$.
2. If the original spins are fixed plus off a rectangular box, flipping the repair of any component preserves this boundary condition. Indeed the restricted $a$ has coordinate extrema inside the extrema of the original $a$, so the inverse field lies inside the original spin box. An empty color needs no repair.

The same support argument applies to each color of a component in a union of two defect sets. Component repairs add modulo two, even if their bounding boxes overlap.

## 3. A quenched summable bound

Use finite plus-boundary boxes, including every interaction touching the box. Relative to all plus the weight of a defect set $F$ is $\exp(-2\sum_{v\in F}J_v)$. Consider one sample or two independent samples at **the same** disorder, possibly in different boxes. For a prescribed union component $C$ with prescribed nonempty membership at each vertex, delete it from the indicated colors using the lemma. The map is injective on this event because the removed sets are fixed. Its weight ratio before over after is
$$
 W(C)=\exp\left(-2\sum_{v\in C}m_v J_v\right),\qquad m_v\in\{1,2\}
$$
where $m_v$ is the number of replicas using that vertex. This bounds the probability for fixed disorder. Averaging that bound gives
$$
 \mathbb E W(C)=\prod_{v\in C}\exp(-10m_v+2m_v^2)\le e^{-8|C|}.
$$
This estimate includes double occupancy at a common bond. It does not replace a quenched Gibbs law by an annealed one.

At most $(4D)^{n-1}=96^{n-1}$ connected $n$-sets contain a specified vertex: encode a rooted ordered spanning tree by its walk of $2(n-1)$ up/down steps and at most $D$ neighbor choices per tree edge. For a box of a component meeting a fixed spin site there are at most **two** vertex types per anchor and $(4n+1)^3$ possible anchor positions. We can use just type $A$ for a single nonempty finite repair, since $a=0$ implies $b=0$. For two samples we may use both types and $3^n$ colorings.

For any fixed finite spin set $S$, sum $W(C)$ over **all** colored connected sets of size at least $r$ whose coordinate box meets $S$, with both vertex types allowed. Denote this sum by $B_r(J,S)$. Even ignoring the relation,
$$
 \mathbb E B_r(J,S)\le 2|S|\sum_{n\ge r}(4n+1)^3 96^{n-1} 3^n e^{-8n}.
$$
Since $e^{-8}<1/2500$ and $288/2500<1/8$, the sum is finite with exponentially decreasing tail. Almost surely $B_r\to0$ simultaneously for all finite $S$. This single random majorant works for every pair of boxes.

In a single sample a minus spin requires some repair touching that site. Rooting at an $A$ vertex as above bounds its mean probability uniformly in volume by
$$
 \sum_{n\ge1}(4n+1)^3 96^{n-1}e^{-8n}
 \le {125\over2500}\,{1+4r_0+r_0^2\over(1-r_0)^4}<1/8,
 \qquad r_0=96/2500 .
$$
Here $(4n+1)^3\le125n^3$ and we summed $\sum n^3r_0^{n-1}$. The factor of two is unnecessary in this last bound because of the choice of root.

## 4. Existence and purity of the reference phase

Let two plus-boundary rectangles both contain the $R$-neighborhood of $S$. Pair independent configurations in them. Unless there is a union component with box meeting $S$ and diameter at least $R$, swap the colors on **all** union components whose boxes meet $S$. Their repairs fit both volumes. The operation is an involution preserving the union and the product weight. By additivity of the repairs it exchanges the spins on $S$. Its exceptional probability is at most $B_{\max(1,\lfloor R/2\rfloor)}(J,S)$. Thus every fixed local expectation is Cauchy uniformly over such boxes. Write $\alpha_J$ for the limit. It is measurable and translation covariant by this exhaustion independence, and is Gibbs by the finite-range conditional equations. In particular $\mathbb E\alpha_J(s_0)>3/4$.

With both boxes identical the same swap leaves spins outside the $R$-neighborhood unchanged on the good event. For bounded cylinder functions $f$ on $S$ and $g$ supported outside the neighborhood, use
$$
 \operatorname{Cov}(f,g)=\mathbb E_{J,\mathrm{pair}}[(f_1-f_2)g_1],
$$
where the expectation on the right holds the disorder fixed. The good part cancels, and the modulus is at most twice the product of sup norms times the exceptional bound, independently of the support size of $g$. Pass to the limit, then approximate arbitrary bounded exterior events by cylinders in the exterior. Tail events are independent of every cylinder and therefore trivial. This proves purity: a Gibbs component absolutely continuous with respect to $\alpha_J$ has density measurable outside each finite box by the common conditional equations, hence constant by tail triviality.

For a finite change in couplings the plus-box limit is tilted by $e^{-\Delta H}$ and normalized, directly by the finite-volume identity. We will also obtain this property for the precise mixed state needed below.

## 5. The mixed state and its full covariance

Let $K=\{h\in\mathbb F_2^{\mathbb Z^3}: Ph=Qh=0\}$, a compact group with Haar probability $dh$. Its action $T_h$ adds $h$ to spin bits. Define
$$
 \Gamma_J=\int_K T_h\alpha_J\,dh,\qquad \kappa_J=\delta_{\Gamma_J}.
$$
Each transformed state is pure Gibbs since the action preserves every interaction and has an inverse. Hence this integral is a pure-state decomposition. It is translation covariant by translation invariance of Haar measure and covariance of $\alpha_J$. For resampling finitely many active couplings the tilt $e^{-\Delta H}$ is invariant under $K$, so the normalizing factors in all components are identical. The tilted mixture is exactly $\Gamma_{J+\Delta J}$. Product disorder is stationary for each such resampling. This proves full joint invariance under the stated translations and resampling, including changes of both signs and magnitudes. The joint law is a graph over the ergodic product law, so it is itself translation ergodic and in particular indecomposable. It is a statement about the atom itself. Section 7 gives a periodic construction and an extension to finite changes on arbitrary shapes.

## 6. All overlaps and the conditional cluster

For a cluster $X$ let $F_X=\sum_{i\in X}x^{i_1}y^{i_2}z^{i_3}$, now using **positive** exponents for the spin character $\chi_X(h)=(-1)^{\sum_{i\in X}h_i}$. The character is trivial on $K$ precisely when $F_X$ is in the Laurent ideal $(P,Q)$. Indeed the translates of $P,Q$ are all the defining rows. A finite linear functional outside their linear span can be separated from it by a linear functional on the space of finite rows, that is, by a bit field in $K$. The quotient by those rows is
$$
 \mathbb F_2[t,t^{-1},(1+t)^{-1},(1+t+t^2)^{-1}]
 \quad\text{via}\quad (x,y,z)\mapsto (t,1+t,1+t+t^2).
$$
This follows by substitution and localization. It is a domain. Distinct translation monomials stay distinct by unique factorization, since the three displayed polynomials $t,1+t,1+t+t^2$ are distinct irreducibles. Thus all translates of a nontrivial character are pairwise distinct and orthogonal under Haar probability. The singleton is nontrivial.

Draw $h,h'$ independently with Haar law. The pair product of expectations of $s_{X+i}=\prod_{j\in X+i}s_j$ equals
$$
 \alpha_J(s_{X+i})^2\,\chi_{X+i}(h+h').
$$
For a nontrivial character the expected square of its spatial average with these deterministic weights over a side-$L$ cube is at most $L^{-3}$, conditional on $J$. Summability and Borel–Cantelli give convergence to zero for the full sequence of centered cubes. For a trivial character the signs are one, so the spatial limit is
$M_X=\mathbb E[\alpha_J(s_X)^2]$ by the ergodic theorem for the iid disorder under lattice translations. The same limit $M_X$ holds for every self-overlap, trivial character or not. All statements hold simultaneously for the countably many finite clusters. Equivalently, exhaustions that omit translates crossing the box boundary give the same answer.

In particular, the singleton pair overlap is zero while $M_{\{0\}}\ge (\mathbb E\alpha_J(s_0))^2>9/16$. An atom in the pure-state law would give a positive probability of two identical pure draws, which is impossible. This also proves nontriviality of $\Gamma_J$ and the DF property at the metastate atom. For strictly positive summable weights the pair total is constant, strictly smaller than the self total by at least the singleton contribution. In the Hilbert representation the off-diagonal Gram law can be realized by a single vector of squared norm the pair total, with the remaining self term on the diagonal. Directly, for two independent bounded Hilbert vectors with constant inner product, the centered inner product is zero almost surely by conditioning. Its second moment is the squared Hilbert–Schmidt norm of their common covariance, hence the vector is constant almost surely in the separable representation. Conditioning on it leaves the whole diffuse DF law. This is type Ib.

## 7. Periodic boundary conditions select the two limits

This section ensures that the covariant atom can also be obtained by a disorder-independent sequence of ordinary periodic cubes. Take the bonds anchored in a centered cube of side $L$ and wrap their interactions. A periodic defect pair in the image of $(P,Q)$ has exactly $|K_L|$ preimages, where $K_L$ is the simultaneous periodic kernel. Thus its weight is proportional to the same defect weight as before, and conditional on it the spin law is uniform on its fiber.

**Comparison with a plus box.** Work on the same torus of check labels with two independent samples at fixed disorder. The first is periodic. The second is a plus box of radius $\lfloor L/5\rfloor$ around the origin, embedded in the torus, including the collar of affected checks. Let $h_L=\lfloor L/32\rfloor$. Every component of the union of size less than $h_L$ lifts to an ordinary finite component in the covering lattice. To see this, lift a spanning tree with steps of sup norm at most two. A cycle with fewer than $h_L+1$ steps cannot have nonzero displacement in $L\mathbb Z^3$, so all edges agree. Each relation touching the component then lifts consistently since its occupied vertices form a clique with their given offsets. No other occupied vertex of the relation can fall in a different component. Thus each color satisfies the finite relation, and its repair projects to an exact periodic flip. For the second sample, its own nonempty part lifts in the ordinary central coordinates, since all its defects lie in the central box with a fixed collar. Its repair fits the plus box by the extrema argument.

With disorder averaged, the probability of **any** union component of size at least $h_L$ is summable in $L$. Here one must allow periodic obstructions to deleting an individual large component. Delete *all* large components together. What remains in each color is the sum of the small repairs just described, hence admissible. For a specified colored collection of large components this is an injection on defect pairs, with the fiber multiplicity constant. The disorder average of the weight ratio is at most $e^{-8n}$ for $n$ vertices in total. Summing over collections of disjoint components gives at most
$$
 e^{U_L}-1,\qquad
 U_L=2L^3\sum_{n\ge h_L}96^{n-1}3^n e^{-8n}.
$$
Indeed order the components, bound each rooted count separately, drop disjointness in the resulting numerical sum and divide by the factorial of their count. This is summable for large $L$. Consequently the fixed-disorder exceptional probability tends to zero for almost all $J$, by summability of its expectation.

On the good event reconstruct the first spin field by summing the projected small repairs in its color and adding a uniform independent member of $K_L$. Reconstruct the second by its repairs without a kernel term. The sum of repairs in the first color may depend on the pair, which makes no difference because of the uniform fiber. For a fixed finite $S$ swap colors of all components whose lifted boxes project onto any site of $S$. For large $L$ these entire boxes are central and fit the plus box since their diameter is below $2h_L$. This involution preserves the product defect weight and exchanges the two reconstructed fields on $S$ before the kernel term. Hence for any spin monomial on $S$,
$$
 \langle s_S\rangle_{J,L}^{\rm per}=
 \left(\int_{K_L}\chi_S\,dh\right)\langle s_S\rangle_{J,\lfloor L/5\rfloor}^{+}+o(1).
$$
The error is bounded by twice the exceptional probability. In doing the swap one may use the same kernel member in both reconstructions of the periodic sample.

**The periods.** For $L=2^k$, in characteristic two $P^L=1+x^L+y^L=1$ on the torus, so $K_L$ is zero. For $L=2^k+1$ the result is also a zero kernel. Restrict all shifts to $K_L$. There $y=1+x$ and $z=1+x+x^2$. Raising the first equality to the $2^k$ power gives $y^{-1}=1+x^{-1}$. Multiplication by $y$ gives $1=x+x^{-1}$, so $z=1+x+x^2=0$ on the kernel. Since the shift $z$ is invertible, the kernel is zero.

For $L=2^k-1$, a trivial character on $K$ is trivial on $K_L$ as well. For any fixed nontrivial one, substitute a field element $t\in\mathbb F_{2^k}$ in the quotient formula of Section 6. Exclude zeros of $t(1+t)(1+t+t^2)$ and of the nonzero numerator of the substituted $F_S$. For all large $k$ some element remains, by the degree bound for roots. The three nonzero coordinates have $L$th power one. This evaluation kills the periodic relations and $P,Q$ but not $F_S$, proving that $F_S$ is outside the finite row span. Its average character on $K_L$ is therefore zero. This proves the two local limits, by the basis of finite spin monomials. In particular the limiting paired law of disorder and state on the latter sequence is $\nu(dJ)\delta_{\Gamma_J}$.

**Changes beyond the support.** If covariance is requested even for arbitrary finite modifications on otherwise absent shapes, define the extension by the same periodic limits, including the modified terms. One may sum terms anchored in the centered cube, with a fixed lexicographic anchor and diameter below $L/4$. Every fixed finite modification is then eventually an ordinary bounded local tilt and commutes with taking the limit after normalization. Absolutely summable changes follow by uniform approximation, as the omitted interaction energy is at most the omitted absolute sum. This defines a consistent version on those modified environments, without requiring Haar weights to stay uniform for a symmetry-breaking change outside the sampled bond law.

## 8. Relation to previous work

[Read](https://arxiv.org/abs/2406.13071) develops the definitions and classification and explicitly discusses the possible exclusion of DF atoms by full joint invariance near the end of the paper (p. 64 of the PDF consulted). The examples in Sec. IV C involving ordered slabs and the distinctions concerning metastate averages are relevant. Our interaction shapes couple all three directions. The group used here has no common nonzero translation period by the character computation. In particular there is no decomposition into independent ordered planes used in the proof. Polynomial representations of fractal Ising symmetries and related code models are established tools, see [Yoshida](https://arxiv.org/abs/1302.6248). The proposed contribution is the positive-temperature quenched construction at a periodic metastate atom and the verification of every cluster overlap, with the different periodic limits as a further check. No Gaussian component on **absent** shapes is being assumed, and no general theorem requiring such components is invoked.
