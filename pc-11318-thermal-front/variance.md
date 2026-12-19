# A length-independent variance estimate in the thermal right norm

Let $\rho$ be a finite open-chain Gibbs state in the setting of the main theorem. For an interval $J$ integrate the operator over $J$ against the Gibbs state of the **isolated open interval** $J$, leaving the outside untouched, and insert an identity on $J$. Denote this map by $E_J$. We prove
$$
 \|F-E_JF\|_\rho^2\le c\sum_{j\in J}\sum_Q\|[Q_j,F]\|_\rho^2,\qquad
 \|F\|_\rho^2=\mathrm{Tr}(\rho F^\dagger F).                         \tag{V}
$$
Here $Q$ runs through a fixed single-site unitary Weyl basis. The finite constant depends on the interaction, temperature and local dimension only. It need not stay bounded as the temperature tends to zero. For a product of two such chains erasing $J$ in both copies, sum the right side over probes in either one copy. The conclusion holds for arbitrary operators, including operators joining the copies.

## Inputs and choice of norm

Use [Bluhm, Capel and Pérez-Hernández](https://arxiv.org/abs/2104.04419). Temperature is absorbed into the interaction. Their Corollary 3.4(i) bounds $e^{-\beta H/2}e^{\beta H_0/2}$ and its inverse in operator norm, uniformly when $H_0$ deletes the interaction at one cut. Taking the square of this operator in the order $B^\dagger B$ and then comparing traces shows that the Gibbs weights before and after a cut bound each other in positive operator order up to fixed factors. Apply this twice to isolate an interior interval. It follows that one may pass between the two weights on either side of (V) for a constant cost.

The second input is the following estimate for the Gibbs state $\sigma$ on an arbitrary finite open interval split into $D B F'$ in that order. Denote its marginal off $B$ by $\omega$ and the product of the marginals on $D,F'$ by $\tau$. Then
$$
                 (1-\epsilon)\tau\le\omega\le(1+\epsilon)\tau,
 \qquad \epsilon=c_0 e^{-\mu |B|}.
$$
Indeed infinite-chain exponential clustering for translation-invariant finite-range systems in one dimension at each fixed finite inverse temperature, Theorem 6.2 and Proposition 8.1 of the same reference give an operator-norm bound of this size on $\tau^{-1}\omega-1$ (use $\lfloor |B|/3\rfloor$ in Proposition 8.1). By similarity the Hermitian $\tau^{-1/2}\omega\tau^{-1/2}-1$ has its eigenvalues in the same interval. The case $\beta=0$ follows directly. Ordinary decay of scalar two-point functions on fixed supports alone would not justify this use with long outer blocks.

The overlapping-interval recursion is related to the gap arguments in [Bergamaschi and Chen, Sections III–V](https://arxiv.org/abs/2510.08533). We include the proof in the right norm because a bound in an inner product with thermal factors on both sides of the operator would require a further comparison.

## Bisection on the isolated interval

Take the whole chain for this step to be the isolated interval $J$ with state $\sigma$. For $I\subseteq J$ an interval let $d_I$ be the distance of $F$ in the $\sigma$ norm to the space of operators supported off $I$ (identities on $I$). We prove a uniform bound on $d_I^2$ by the commutator sum over $I$ in that same norm. The minimizing projection for a proper subinterval need not be a physical channel.

Write $J=E_1 L B R E_2$ and $I=L B R$. Let $\mathcal M,\mathcal N$ be the spaces off $LB,BR$ respectively, and $\mathcal H$ their intersection, the space off $I$. All inner products within their sum use only the marginal $\omega$ off $B$. In the product metric $\tau$ across $E_1 L$ and $R E_2$, the projections onto these two spaces commute with product the projection onto $\mathcal H$. Indeed $\mathcal M$ restricts only the first tensor factor to operators on $E_1$, and $\mathcal N$ restricts only the second to operators on $E_2$. The metric within each factor can be arbitrary.

Take unit vectors $m,n$ for the true metric in $\mathcal M,\mathcal N$ respectively, each orthogonal to $\mathcal H$. The difference of the two inner products on any vectors $x,y$ off $B$ is bounded by $\epsilon\|x\|_\tau\|y\|_\tau$ by the preceding order estimate on the metric. Thus $\|P^\tau_{\mathcal H}m\|_\tau\le\epsilon\|m\|_\tau$, and likewise for $n$. Commutation in the product metric gives
$$
 |\langle m,n\rangle_\sigma|\le(\epsilon+\epsilon^2)/(1-\epsilon)=:\kappa.
$$
Use this only for sufficiently wide $B$ that $\kappa<1$. On the true orthogonal complement of $\mathcal H$ the sum of the two true projections has norm at most $1+\kappa$. This follows by bounding the squared norm of the addition map from the direct sum of the two residual spaces by $1+\kappa$, using the cross inner product bound. Subtract the common projection of $F$ and obtain
$$
                 (1-\kappa)d_I^2\le d_{LB}^2+d_{BR}^2.
$$

At large $m=|I|$, choose disjoint possible overlaps of width $\lfloor\sqrt m\rfloor$ inside the middle third, at least $c_1\sqrt m$ of them. Both children have length at most $3m/4$. Average the last inequality over the choices. In the child commutator sums each site is counted once plus at most $1/(c_1\sqrt m)$ on average. Thus a common child constant is multiplied by at most
$$
                 \frac{1+1/(c_1\sqrt m)}{1-O(e^{-\mu \lfloor\sqrt m\rfloor})}.
$$
The product down any branch is bounded uniformly. Going backwards from a fixed large cutoff, the parent lengths increase by at least a factor $4/3$, making the sum of the excesses finite.

For bounded lengths of $I$, cut it out and replace its isolated Gibbs state by the normalized identity. This changes the metric by bounded factors since $|I|$ is bounded. In that metric the independent single-site Weyl twirls $T_j$ are commuting orthogonal projections. Their product is supported off $I$. The squared distance to the product projection is at most the sum of the squared distances to $T_j$. Each single-site term is bounded by the mean squared commutator by Jensen's inequality and left unitary invariance. Comparing back proves the base case.

At $I=J$ the minimizing projection is integration against $\sigma$, proving (V) for an isolated chain. An independent outside system can be included by expanding in an orthonormal operator basis of its weighted space. For two independent copies the two interval projections commute in the cut product metric and the squared distance to their product is bounded by the sum of their squared distances. Finally compare to the uncut weights as above. The actual map used in (V) is a unital completely positive contraction in operator norm, even though it need not be the orthogonal projection in the original uncut metric.
