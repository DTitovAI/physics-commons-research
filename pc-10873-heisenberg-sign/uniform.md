# One low-temperature threshold on a fixed graph for all polynomial degrees

**Theorem.** Fix a finite graph and fixed positive interaction weights on its edges. Edges of weight zero can simply be omitted. For three-component spins as in [the main proof](proof.md), there exists a finite $K_0$ depending only on this weighted graph such that for **all** $K\ge K_0$ and **all** pairs of overlap monomials the covariance is nonnegative. This includes arbitrary graphs, arbitrary positions of the measured pairs and arbitrarily large integer exponents. By bilinearity the conclusion holds for polynomials with nonnegative coefficients.

On a connected graph there is a quantitative version. Use the finite delays $k(e,f)$ of Sections 2 and 7 of the main proof, with the convention of omitting infinite delays from sums. For $p,q$ the nonnegative integer multiplicities, $t=1/K$ and $s(x)=\min(1,x)$, there is a graph-dependent constant $c>0$ such that for $K\ge K_0$
$$
 \log\frac{\langle X^{p+q}\rangle}{\langle X^p\rangle\langle X^q\rangle}
 \ \ge\ c\sum_{e,f:\ k(e,f)<\infty} t^{k(e,f)}s(tp_e)s(tq_f).      \tag{U1}
$$
On a connected graph all these moments are positive for such $K$. If the right side vanishes, independence holds by Section 7. One-vertex cases and constant factors are immediate.

This argument builds directly on [Bo Chen, issue 840](https://github.com/OpenRSI-Foundation/physics-commons/issues/840), in particular the [cap calculation and mixed increments in Sections 2–4](https://github.com/bochencs/frontier-p64-on-griffiths2/blob/f8272110b30bd4b579c2c8b46c9aa0ce20e94dfc/Proof.md). Chen proves uniformity when the cubic term is strictly positive at every balanced pair. We use higher delays, a differential substitution and a grouping of small coordinates to handle vanishing cubic terms. Part IV treats disconnected graphs.

## I. Uniform cap expansion on a connected graph

Write $w$ for the vector of interaction weights, extended by zero to all missing pairs. Pin one spin and restrict all others to a small fixed north cap with every overlap greater than $1/2$. For $a\ge0$ on all pairs put
$$
 I_t(a)=\int_{\rm cap}\exp\left[-\frac1t\sum_e w_e(1-X_e)
                          +\frac1t\sum_e a_e\log X_e\right]d\mu.
$$
Denote the full integral with the baseline exponential and the factor $X^p$ by $Z_t(p)$. For integer $p\ge0$,
$$
                    Z_t(p)=I_t(tp)(1+O(e^{-\eta/t})),              \tag{U2}
$$
with constants uniform in the exponents. At every fixed finite order $M$,
$$
          \log I_t(a)=C_t+\sum_{j=0}^M t^j H_j(a)+O(t^{M+1}),\qquad
          H_0(a)=-\log\det L_{w+a}.                               \tag{U3}
$$
Here $L$ in a determinant is grounded. For $j\ge1$ the coefficients and their derivatives to every fixed order are bounded on the whole orthant. The positive-order derivatives of $H_0$ are bounded as well. We detail the estimates since higher orders are needed.

In the coordinates of Section 3 of the main proof put $D_e=|x_i-x_j|^2$, $z_i=|x_i|^2$, $h=w+a$, and $S=\sum h_e D_e$. Connectivity gives $\sum z_i\le C S$. Exactly,
$$
 1-X_e=\frac t2 D_e+
 \frac{t^2(z_i-z_j)^2}{2(\sqrt{1-tz_i}+\sqrt{1-tz_j})^2}.
$$
The log of the density after division by the Gaussian $e^{-S/2}$ consists of the area Jacobian, a sum with weights $h_e/t$ times the second term with a minus sign, and the terms $a_e(\log X_e+1-X_e)/t$. Taylor expansion through any fixed order $M$ gives polynomial coefficients bounded by $C_M(1+S)^{j+1}$ at order $j\ge1$ and remainder bounded by $C_M t^{M+1}(1+S)^{M+2}$ where $tS$ is small. Indeed $(z_i-z_j)^2\le4(\max z_i)D_e$, each interaction term retains a factor $D_e$, and $\sum h_eD_e=S$. At fixed $x$ differentiation in a weight removes that weight, still with $D_e\le C S$. The log density is affine in those weights.

On $S\le t^{-1/8}$ the log correction is uniformly small. Exponentiate and multiply out to the required order. The remainder is $t^{M+1}$ times a polynomial bound in $1+S$ also after any prescribed finite number of weight derivatives, by the product rule and the preceding bounds. Derivatives of the Gaussian contribute polynomial factors. Outside this ellipsoid the exact cap density is bounded by a constant times $e^{-S/2}$ since $-\log X_e\ge1-X_e$. Each derivative adds at most a factor $C S$ on the cap by the same exact identity. Take derivatives before splitting the domain. In the normalized Gaussian, $S$ has a fixed chi-square law, so all the integrated errors are bounded by the Gaussian integral times $O(t^{M+1})$. That integral, with coordinate scaling and sphere normalization, is a constant times $t^{|V|-1}/\det L_h$. Log derivatives of its weight-dependent part are bounded since $L_h^{-1}$ is uniformly bounded. Divide by it and take logarithms to obtain (U3). The same reasoning applies with just linear overlaps and parameters in $h$.

For (U2), off the cap spend half the baseline exponent on the fixed positive energy gap. The remaining absolute integrand is at most $\exp[-\sum h_e(1-|X_e|)/(2t)]$. Retain a spanning tree of maximum product of weights. Integrating a leaf costs at most $C t/h_e$ since the projection of a uniform three-component spin is uniform on $[-1,1]$. By the matrix-tree identity the maximum tree product is at least $\det L_h$ divided by the finite number of possible trees. This is the Gaussian prefactor up to a bounded factor. Comparison with (U3) gives (U2), including when powers are odd.

## II. The first mixed coefficient survives the logarithmic insertion

For a function $H$ of the added weights write
$$
                   \Delta H=H(a+b)-H(a)-H(b)+H(0).
$$
Use two lists of coordinates, called red and blue, for $a,b$. The two copies of the same physical coordinate count as different variables. For this part restrict to any pair of supports on which every cross delay is at least $j$. Then
$$
 \Delta H_i=0\quad(i<j),\qquad
 \Delta H_j\ge c_j\sum_{k(e,f)=j}s(a_e)s(b_f).                    \tag{U4}
$$
The right side only includes the chosen supports. If all delays are larger than $j$ then $\Delta H_j=0$. The constants can be chosen uniformly over the finitely many support choices.

First use the **linear** source integral with extra energy $\sum u_e(1-X_e)$ in place of the logarithmic insertion, and call its log coefficients $B_i(u)$. The criterion in Sections 2 and 7, including stability, implies that on this whole face each mixed derivative $\partial_e\partial_f B_i$ is zero for $i<j$ and nonnegative for $i=j$. Indeed these are the coefficients of the single-pair covariance after division by $t^2$ at the new weights $w+u$. The cap and full coefficients agree for any finite weights and differentiated integrals by the fixed baseline energy gap. The order-$j$ derivative is strictly positive at zero for each pair of delay exactly $j$. The second derivative for a repeated coordinate is interpreted in the same way. Integrating mixed derivatives proves the vanishing and monotonicity of $\Delta B_j$ in each variable. Clip every coordinate at a sufficiently small common positive constant so that all the stated strict inequalities still have a positive lower bound. Integration over the clipped rectangle proves (U4) for $B_i$.

At $j=0$ the two leading determinant coefficients coincide. For $j\ge1$ the two supports are disjoint since $k(e,e)=0$. To check the substitution, write $u$ for an independent linear source, and let $z$ be the specified nonnegative insertion vector. To finite order in $t$ apply
$$
 {\cal T}_z=\exp\left[-\sum_e z_e\sum_{r\ge2}
                   \frac{(-1)^r t^{r-1}}{r}\partial_{u_e}^{\,r}\right]          \tag{U5}
$$
to the linear **integral**, then set $u=z$. This gives the cap expansion for $I_t(z)$ because $(-t\partial_{u_e})^r$ inserts $(1-X_e)^r$ and $\log X_e+1-X_e=-\sum_{r\ge2}(1-X_e)^r/r$. The identity is a finite-order coefficient rule. Only finitely many derivatives can enter at a given order, and the Taylor estimates in Part I justify the rule at fixed finite parameters. The coefficients so obtained are those of the uniform expansion by uniqueness.

On the chosen face the lower log coefficients $B_i$, $i<j$, are sums of functions of the two colors separately, by the vanishing of mixed increments throughout that face. After removing the common prefactor, the exponential of their truncated sum thus factors. The operator (U5) factors by color and has identity constant term. Consequently the order-$j$ log coefficient from transforming that product is also a sum of separate functions. The contribution of $t^j B_j$ itself passes unchanged to that order, since every nonidentity operator term costs at least one power of $t$. This shows $\Delta H_j=\Delta B_j$ and $\Delta H_i=0$ for $i<j$ on the face. Evaluation at zero coordinates uses one-sided derivatives of the smooth expansions. This proves (U4).

## III. Comparing different scales on the full orthant

Write $R_j=\sum_{k(e,f)=j}s(a_e)s(b_f)$ and $R_{<j}=\sum_{i<j}R_i$. Let $J_*$ be the largest **finite** delay on the fixed connected graph. We claim that for $1\le j\le J_*$
$$
                         \Delta H_j\ge c'_j R_j-C_j R_{<j}.       \tag{U6}
$$
For $j=0$ this follows directly from (U4) with no negative term. Constants for absent levels can be chosen arbitrarily positive on the lower-bound term of size zero.

Here is a proof of (U6) that accounts for vanishing weights at different rates. Decompose $\Delta H_j$ by inclusion-exclusion into anchored differences indexed by subsets $D$ of the colored coordinates. With $x=(a,b)$, the term for $D$ is
$$
     h_D(x)=\sum_{E\subseteq D}(-1)^{|D|-|E|}\Delta H_j(x|_E),
$$
where other coordinates are set to zero. The sum over $D$ is the full increment. Each term with no cross pair of delay at most $j$ is zero by (U4). For $j\ge1$ each term is bounded in absolute value by $C\prod_{i\in D}s(x_i)$, by integrating differences in coordinates below one and using bounded derivatives or bounded values for all remaining differences. In particular $|\Delta H_j|\le C(R_{<j}+R_j)$.

If (U6) fails with $c'_j=c_j/2$, there is a sequence with $R_j>0$, $R_{<j}/R_j\to0$, and $\Delta H_j/R_j<c_j/2$. Indeed the preceding absolute bound forces this when $C_j$ tends to infinity. Pass to a subsequence so the clipped coordinates have limits and every pair contribution of delay $j$ divided by $R_j$ has a limit. Call a coordinate small if its clipped value tends to zero. Write $L$ for all other coordinates.

Take the delay-$j$ pairs giving positive limiting shares. For each such pair let $D_0$ be **just its small endpoints**, possibly empty. Their clipped product is comparable to $R_j$ because all remaining endpoints are bounded below. On $L\cup D_0$ there is no pair of smaller delay, since its clipped product would be at least a constant times $R_j$. On $L$ together with a proper subset of $D_0$ there is also no pair of delay $j$, since its clipped product would be larger than $R_j$ by a factor tending to infinity. Thus the sum of the anchored terms whose small coordinates are exactly $D_0$ is the whole increment restricted to $L\cup D_0$. By (U4) this is at least $c_j$ times the contribution of the selected pairs with that small endpoint set.

Sum over the distinct sets $D_0$. Every other anchored term is $o(R_j)$. Indeed a smaller-delay pair or a negligible delay-$j$ pair in the term gives this by the product bound. A positive-share pair with any additional small coordinate gives it as well, and a term with no qualifying pair vanishes. There are finitely many terms and the selected pairs account for $1-o(1)$ of $R_j$. This contradicts the assumed ratio and proves (U6).

Take $M=J_*+2$ in (U3). The same anchored bound for $j>J_*$ gives $|\Delta H_j|\le C\sum_{i\le J_*}R_i$, since a face of all-infinite delays has vanishing increment to every order. Sum (U6) with weights $t^j$. The negative contributions proportional to $R_i$ carry at least one extra factor $t$ and are absorbed by the positive terms. When $a=tp$, $b=tq$ and at least one finite-delay pair is present, $\sum t^j R_j\ge t^{J_*+2}$ for $0<t\le1$. The uniform $O(t^{J_*+3})$ remainder and the exponentially small errors in (U2) are absorbed as well. This proves (U1). If all present delays are infinite use the exact independence already proved.

## IV. Disconnected graphs with unrestricted degrees

Use the two-colored multigraph of Section 8 of the main proof on the connected components of the physical graph. Inversion and the first inequality dispose of the parity cases there uniformly at all temperatures. If there is no mixed cycle, use the splitting argument in that section with (U1) on every component, including independent copies. This now requires only the maximum of the finitely many component thresholds, regardless of the degrees of the induced polynomials.

With no physical edges the independent-spin proof in Section 8 already suffices. Assume henceforth that at least one such edge exists. It remains to rule out a negative sequence $K\to\infty$ with each color even at every component and with a mixed cycle. Write $J=K w$ on the original vertex set. Pass to a subsequence on which every red or blue exponent is either fixed or tends to infinity. Keep the red and blue supports and parities fixed. Write $A,B$ for the weights given by the diverging red and blue exponents respectively, zero elsewhere, and $a,b$ for their fixed remainder lists. Loops on the component graph are allowed. Diverging red and blue weights on the same pair can be treated as parallel edges. Below $T(H)$ denotes the product over connected components of the spanning-tree sums for the positive weights $H$ on the original vertices, with singleton factors one. Use $r(D)$ for the rank of a list of edges $D$ on the component graph, namely the dimension of its incidence span, equal to the number of vertices minus the number of connected components there including isolates.

**Large powers and the remaining moments.** Denote by $M(a|A)$ the moment of the fixed red list on independent uniform spins, one per component obtained by identifying the endpoints of the $A$ edges on the component graph. Then along this subsequence
$$
        \langle X^{A+a}\rangle_J
        =(1+o(1))\frac{T(J)}{T(J+A)} M(a|A).                    \tag{U7}
$$
The same holds for blue alone and for the sum of the lists. Each remaining moment is strictly positive. After identification every remaining degree is even, and choosing coordinate one throughout gives a positive term.

To prove (U7), the physical weight uses $e^{-J_e(1-X_e)}$ and the diverging powers have absolute value at most $e^{-A_e(1-|X_e|)}$. Let $\lambda$ be the minimum of all positive physical and diverging edge weights, so $\lambda\to\infty$. Outside fixed small neighborhoods of the configurations with all physical overlaps one and $|X_e|=1$ on diverging links, the sum of unweighted penalties has a strictly positive gap. Spend half the exponent on it and integrate a maximum-product spanning forest as in (U2). The result is $O(e^{-c\lambda}/T(J+A))$, uniformly in relative weight sizes.

In each component of $J+A$, fix a root direction and integrate it uniformly at the end. The maximizing configurations have a sign per physical component up to a common sign in each enlarged component. For $h$ physical components and $h'$ enlarged components there are $2^{h-h'}$ choices. Inversion on the physical components leaves the whole integrand unchanged, by even red degrees, so all give the same contribution. Around the all-positive arrangement use tangent coordinates at the root of each enlarged component. The quadratic weight has grounded Laplacian of $J+A$ in each of two coordinates. Its integral including sphere normalization is
$$
                     2^{-(|V|-h')}/T(J+A).
$$
For rigor, put $S=\sum(J_e+A_e)|x_i-x_j|^2$ in these unscaled tangent coordinates. A spanning path gives $\max |x_i|^2\le C S/\lambda$ relative to each root. As in Part I, the log correction is $O((S+S^2)/\lambda)$ on $S\le\lambda^{1/8}$, and the rest within the caps has an exponentially small Gaussian tail in $\lambda^{1/8}$. The fixed factors converge there to their values at the roots uniformly, by bounded degree along the subsequence. Thus root integration gives $M(a|A)$. Multiplication by the sign count leaves $2^{-(|V|-h)}$, the same constant as for the uninserted integral. This proves (U7).

**Forest ratio.** The ratio of the joint moment to the two separate ones is therefore asymptotic to
$$
 \frac{T(J+A)T(J+B)}{T(J)T(J+A+B)}
 \ \frac{M(a+b|A+B)}{M(a|A)M(b|B)}.                             \tag{U8}
$$
Let $d=r(A)+r(B)-r(A+B)\ge0$. If $d>0$ the first factor diverges. It is nondecreasing as any one positive diverging weight increases with fixed support. For a red weight the logarithmic derivative is the effective resistance in $J+A$ minus that in $J+A+B$ between its endpoints, by differentiating the tree determinant. The latter resistance is smaller or equal by the variational characterization as minimum unit-flow energy. The endpoints are already connected in both graphs. Blue is symmetric. Reduce all diverging weights to $\lambda$. With $r_0=|V|-h$, each term $T(J+D)$ for $D$ one of the reduced lists or their union is then comparable to $K^{r_0}\lambda^{r(D)}$. For the lower bound extend a physical spanning forest. For the upper bound each forest has at most $r_0$ physical edges, and $\lambda\le C K$ if physical edges exist. Consequently the ratio is at least $c\lambda^d$.

If $d=0$ the forest factor is at least one. Choose a physical spanning forest and extend by red and blue forests on the component graph. Rank additivity makes their union a spanning forest for all three systems, using just the appropriate sublists for the smaller systems. Take the oriented incidence vectors of this union as a basis of the joint incidence span. A red vector has zero blue coordinates and conversely. The determinant of the sum of weighted coordinate outer products in these coordinates is the tree product, by Cauchy–Binet. Indeed any spanning forest basis changes to any other one by integer matrices in both directions by the unique path representation, hence has absolute determinant one. In smaller systems use only the coordinates of their own forest basis.

Eliminate the red-only and blue-only diagonal blocks by Schur complements. They are positive definite when present and have no mutual off-diagonal entries. Their determinants cancel in the ratio. What remains is
$$
                \frac{\det(H+P)\det(H+Q)}
                     {\det H\det(H+P+Q)}\ge1,
$$
where $H$ is the physical positive definite matrix on its own coordinates and $P,Q$ are positive semidefinite Schur contributions from the two colors. The inequality follows by integrating the log-determinant derivative in $P$ and using inverse order. Empty determinants are one.

**Strictness of the remaining factor when $d=0$.** For any even-degree multigraph on independent spins, identifying two vertices cannot decrease its moment and increases it strictly when the vertices are distinct and connected. Integrate every other spin by spherical contractions. The result is a polynomial with nonnegative coefficients in the mutual overlap. When a path joins the vertices, pair its consecutive ends at all interior sites and pair all remaining legs there and elsewhere arbitrarily. This gives a positive coefficient of a positive power. Setting the overlap to one increases its integral strictly.

Apply this first to the red graph after contracting $A$, identifying further by $B$, and symmetrically to the blue graph. A drop in the incidence rank of the remaining red or blue list means some identification merged two already connected distinct vertices and gives a strict gain. The joint independent moment on the final graph is at least the product by the independent-spin inequality in Section 8, and is strictly greater if the final graph has a mixed cycle.

At least one gain is strict. The original mixed cycle means
$$
 r(A+a)+r(B+b)-r(A+B+a+b)>0.
$$
Indeed a mixed simple cycle gives a nonzero common incidence vector of the two spans by summing along its red segments. Conversely any dependence between independent forests of the two colors contains a mixed cycle. Subtract $d=0$ from this rank deficit. The result is the sum of the two rank drops just described and the mixed rank deficit of $a,b$ after contracting $A+B$, by the rank formula for contraction. Thus one of these three nonnegative integers is positive. This makes the second factor of (U8) strictly larger than one when the first has only been bounded below by one. The remaining graphs and powers are fixed on the subsequence, so this is a fixed strict gain.

In all cases a negative sequence is impossible. This proves the theorem. No estimate uniform in the graph, its positive weights, or its size has been obtained.
