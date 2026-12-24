# 3b. A sharp uniform relative estimate for SU(3)

Let $\nu$ be the induced link probability with plaquette weight $\bar W$ of Part 3. Define
$$
 R_\beta(U)=\mathbb E_{b\ \mathrm{uniform\ flat}}
             \prod_p \frac{W(b_p U_p)}{\bar W(U_p)}
           = q^{3(V-1)}\,\mathbb P_\beta(db=1\mid U).                 \tag{8}
$$
This unnormalized relative factor is distinct from the reflection operation in Part 1. The equality follows by dividing the conditional probability by its value at zero coupling. On link observables $\mu_f(F)=\nu(FR_\beta)/\nu(R_\beta)$. Suppression of the event in (6) says little by itself about this reweighting.

## Theorem 5

For the defining Wilson representation of SU(3), $K=\mathbb Z_3$, $\beta\ge0$ and the tori of Part 1, let $\mathbf 1$ be identity links. Then
$$
 \sup_U |R_\beta(U)-1|=R_\beta(\mathbf 1)-1,\qquad
 \frac1V\log R_\beta(\mathbf 1)=\frac{\beta^6}{8}+O(\beta^7)
 \quad(\beta\downarrow0).                                         \tag{9}
$$
The extremum holds at every coupling. The expansion is uniform over all four periods at least four and even. In particular, along sequences of these tori the uniform relative error in (9) vanishes exactly when $V\beta^6\to0$. If $\beta\to0$ and $V\beta^6\to b<\infty$, it tends to $\exp(b/8)-1$. The worst-case error measures the indicated **relative factor before normalization**, not the change of every local correlation.

## 1. Single-face extremum

Let $\zeta=e^{2\pi i/3}$, $u=\operatorname{Tr}U_p/3$ and $\lambda_j=\operatorname{Re}(\zeta^j u)$ for $j=0,1,2$. These sum to zero and belong to $[-1/2,1]$. Indeed for eigenangles $a,b,-a-b$ the real trace is at least $2t^2-2t-1\ge-3/2$ for $t=|\cos((a+b)/2)|$. Apply this also to each central shift. Hence $\lambda_j=3p_j/2-1/2$ for a probability vector $p$.

The face weight divided by its centre average has expansion
$$
 W(zU_p)/\bar W(U_p)=1+h_p z+\overline{h_p}\bar z,\qquad
 h_p=\frac{\sum_j \zeta^{-j}e^{\beta\lambda_j}}{\sum_j e^{\beta\lambda_j}} .
$$
Write $a_j=e^{\kappa p_j}$ with $\kappa=3\beta/2$, $X=\sum a_j$, $Y=\sum 1/a_j$. Then $|h_p|^2=1-3e^\kappa Y/X^2$. For $\kappa>0$ move any available mass from $p_j$ into a maximal $p_i$. The derivative of $\log(X^2/Y)$ in this direction is
$$
 \kappa(a_i-a_j)\left(2/X-1/(a_i a_jY)\right)\ge0 .
$$
Indeed for the third index $k$, $2a_i a_jY-X=a_i+a_j-a_k+2a_i a_j/a_k>0$. Moving all other mass into the maximal coordinate proves
$$
 |h_p|\le\eta=\frac{e^{3\beta/2}-1}{e^{3\beta/2}+2}.
$$
At identity curvature $h_p=\eta$. The zero-coupling case is immediate.

## 2. Character expansion and the first surviving term

Expand the finite product in (8). Each term labels oriented faces by $0,+1,-1$ modulo three. Averaging the corresponding character over the flat subgroup gives 1 when it is trivial there and 0 otherwise (translate by a point with character different from 1). Write $\mathcal D$ for the surviving labelings. All are closed two-chains, since the flat subgroup includes all link coboundaries. The oriented boundary of each elementary cube belongs to $\mathcal D$ by the definition of flatness. We never need the converse that all cycles survive, which would be false on a torus.

For a surviving labeling $s$, each positive face contributes $h_p$ and each negative face its conjugate. Every such term at identity is $\eta^{|\operatorname{supp}s|}$. The triangle inequality after subtracting the empty term proves the first equality of (9), and gives
$$
 R_\beta(\mathbf1)=\sum_{s\in\mathcal D}\eta^{|\operatorname{supp}s|}.           \tag{10}
$$

Each component of a closed chain, connecting faces sharing an edge, is closed separately. We classify components of at most six faces. Pick a direction used in some face. The faces containing that direction in one occupied unit layer cut the transverse slice in a nonzero closed one-chain. This is conservation at edges in the picked direction. Its supporting graph has no vertex of degree one, so it contains a cycle. The transverse graph is simple and bipartite, hence there are at least four of these faces. With at most six faces there can only be one such layer. The transverse boundary edges in each end slice must be canceled by at least one tangential face there. The slices are distinct. Equality forces four side faces and exactly one cap at each end. Both caps must bound the same square up to translation. Thus the component is an elementary cube boundary. Closedness fixes its two possible orientations including the sign of the common nonzero coefficient. This argument also excludes a winding four-cycle with no one-face cap.

At fixed finite lattice size $h_p=\beta u_p/2+O(\beta^2)$. The first possible term of (8) beyond 1 is therefore
$$
 \frac{\beta^6}{32}\sum_{\text{elementary cubes }c}
       \operatorname{Re}\prod_{p\in\partial c}u_p^{[c:p]},              \tag{11}
$$
where a negative incidence means conjugation, never reciprocal. In particular this term is nonzero at identity. The uniform logarithmic conclusion needs another argument since disconnected terms proliferate.

## 3. Bounds independent of the volume

There are $4V$ elementary cubes. Put $t=2\eta^6$. A collection of face-disjoint cube boundaries always survives, and either orientation on each cube is allowed. Different collections have to be counted without duplication. **For the lower bound restrict to cubes with no common edge**, so their components recover the collection uniquely. A cube has 12 edges and an edge belongs to at most 12 elementary cubes (choose two of three transverse directions and one of four positions). Thus the exclusion graph has degree at most $D=132$. Writing $Z(A)$ for the independence polynomial at activity $t$ on any subset of the cubes, deleting any vertex decreases $Z$ by a factor at most $1+t$, by splitting according to occupation. Adding a vertex therefore increases it by a factor at least $1+t/(1+t)^D$. This gives
$$
 4V\log(1+t/(1+t)^D)\le\log R_\beta(\mathbf1).                        \tag{12}
$$

For the upper bound drop all compatibility constraints between possible connected components and the global homology constraint, retaining closedness of each component. This overcounts by a product of $1+$ component weight. Its logarithm is bounded above by the sum of those weights. Six-face components contribute exactly $8V\eta^6$. A face has at most 20 edge-neighbors. A connected support of size $n$ can be visited by a rooted tree walk of length $2(n-1)$. Thus at most $6V\,20^{2(n-1)}2^n$ signed supports occur at that size. For $800\eta<1$,
$$
 \log R_\beta(\mathbf1)\le 8V\eta^6+
             6V\,20^{12}(2\eta)^7/(1-800\eta).                         \tag{13}
$$
By (12)–(13), $V^{-1}\log R_\beta(\mathbf1)=8\eta^6+O(\eta^7)$ with absolute constants. Since $\eta=\beta/2+O(\beta^2)$, this proves (9). Necessity of $V\beta^6\to0$ first follows from (12), which forces $\eta\to0$ if the relative error vanishes, and then from (9). Sufficiency and the finite crossover follow by exponentiation.

**Scope.** If $\delta=R_\beta(\mathbf1)-1<1$, normalization costs at most $2\delta/(1-\delta)$ in the difference of expectations for tests bounded by 1. A growing test norm must be included in that estimate. The small-$\beta$ scale is a strong-coupling control and provides no ultraviolet weak-coupling bound. The extremal and conditioning statements concern the stated auxiliary construction only.

## 4. The term can affect an actual observable

At fixed finite lattice, call the cube sum in (11) $Y$ (without its coefficient). The incidences make each summand invariant under independent central link shifts because a cube boundary has zero boundary. Let $\nu_0$ denote Haar links. For a fixed bounded test $F$, analyticity at zero and (8) give
$$
 \mu_f(F)-\nu(F)
 =\frac{\operatorname{Cov}_\nu(F,R_\beta)}{\nu(R_\beta)}
 =\frac{\beta^6}{32}\operatorname{Cov}_{\nu_0}(F,Y)+O_V(\beta^7).
$$
The function $Y$ is maximal at identity and is nonconstant. Changing just one link to a noncentral SU(3) element makes the normalized trace modulus strictly less than one on its incident plaquettes. At least one cube summand decreases strictly and no other can increase. By continuity and full Haar support the variance is positive. Taking $F=Y$ therefore gives a strict leading coefficient. Since this covariance is a sum over single cubes, at least one **local** cube test has strictly positive leading coefficient as well. No scaling of this local coefficient to a continuum field is inferred.

## 5. Reverse check at weak coupling

There is also a uniform asymptotic at the other end of the same extremal problem. Put $x=\exp(-3\beta/2)$. By the all-coupling extremum and (8),
$$
 \sup_U\mathbb P_\beta(db=1\mid U)
   =(1+2x)^{-6V}\sum_{b:\,db=1} x^{\#\{p:b_p\ne1\}}.                  \tag{17}
$$
Indeed at identity links the three mark weights are proportional to $1,x,x$. On the dual four-dimensional grid, closed face cochains are closed two-chains. A face is replaced by its transversely oriented dual face, and each primal cube constraint becomes conservation at its dual edge. This time all winding classes are included. The estimates (12) and (13) use only that each component is closed and all unions of edge-disjoint elementary cube boundaries are allowed. They therefore apply to the sum in (13a) with $x$ in place of $\eta$, even with the winding classes. Hence uniformly in the periods as $\beta\to\infty$,
$$
 \frac1V\log\sup_U\mathbb P_\beta(db=1\mid U)
       = -6\log(1+2x)+8x^6+O(x^7).                                  \tag{18}
$$
In particular if $V\to\infty$ and $Vx\to b$ with $0\le b<\infty$, the supremum tends to $e^{-12b}$. For $\beta=(2/3)\log V$ it tends to $e^{-12}$. This improves the two different exponents in (7) for that crossover. It concerns the *most favorable* link configuration for auxiliary flatness. It is not an estimate from below for a physical Wilson average.

As an independent check of the crossover, at identity the number of nonidentity marks has the binomial law with $6V$ trials and probability $2x/(1+2x)$. Its zero-count probability tends to $e^{-12b}$. Any flat configuration with at least one such mark must have a pair sharing a cube, since a single nonidentity face in a cube violates its constraint. The union bound over $4V$ cubes and 15 pairs per cube gives an extra probability at most $60V(2x/(1+2x))^2$, tending to zero. This second argument uses neither the connected count nor a gas expansion.
