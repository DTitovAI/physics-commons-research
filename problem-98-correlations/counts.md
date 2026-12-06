# Restrictions on a competitor at the physical exchanges

Work in units of the strong dimer coupling. All three periods are even and at least four. Let $G=63/100$, $h=9/100$, and $D=\sum_i Q_i$. The projector $Q_i$ has eigenvalues zero on a singlet and one on a triplet. Write $T_i$ for the total spin of this pair. Use $i\sim j$ for neighboring dimer centres in a layer, each bond counted once, and $V$ for the vertical sum of $T_i\cdot T_j$.

On these boxes the shifted physical Hamiltonian is

$$
K=H(G,h)-E_D=A+R+R^*,\qquad
A=D+\frac{G}{2}\sum_{i\sim j}T_i\cdot T_j+hV,\qquad [D,R]=R.
$$

Indeed each directed planar triangle $T_i\cdot S_{j,a}$ splits into $T_i\cdot T_j/2$ and $T_i\cdot (S_{j,a}-S_{j,b})/2$. Exchange of the two spins of $j$ makes the difference odd. It therefore takes the singlet to the triplet or the triplet to the singlet. Include $G$ in $R$. The operator $A$ preserves every distinct occupation pattern.

## Two auxiliary inequalities

The rational fragments give
$$
A+\rho(R+R^*)\succeq \kappa D.
$$
We use $(\rho,\kappa)=(231/250,9/2000)$ for the [18-spin calculation](damped/proof.json) and $(119/125,9/5000)$ for the [20-spin calculation](nine/proof.json). Each calculation reconstructs its own operator. On a full triangle the first construction replaces the two tip coefficients by fractions $(1+\rho)/2$ and $(1-\rho)/2$ of the original weight. The second retains fraction $\rho$ of the original planar triangles and supplies the rest as total-spin bonds between complete neighboring dimers. The physical Pauli sum is checked directly in both cases. The parameter $\rho$ multiplies only the part changing the triplet count. It is distinct from the physical exchange $G$. The following deductions concern the actual $K$, with both physical exchanges at their targets.

The diagonal operator obeys $49D/400\preceq A\preceq(1+G+h)D$. For the lower bound fix a pattern and each occupied centre in turn. Couple its spin one first to all six possible neighbours with coefficient $h$, then to the four planar ones with coefficient $G/2-h$. Coupling a spin one to a bath of total spin at most $m$ costs at most $m+1$ by angular momentum addition. The sum counts each bond twice. This gives $1-5G/4-h=49/400$. For the upper bound each pair exchange is at most one on the occupied pair.

## Interpolation and local phase changes

Two unrestricted inequalities in the [main proof](README.md) hold at $(g_b,h)=(0.615503,0.09)$ and $(G,h_s)=(0.63,0.041691)$. Put $a=G/g_b-1$ and $b=h-h_s$. They imply, respectively,
$$
K\succeq-a(D+hV),\qquad K\succeq bV.
$$
Multiplying by $b/(b+ah)$ and $ah/(b+ah)$ and adding gives $K\succeq-cD$, with $c=ab/(b+ah)<113/5000$. Combine $7/96$ of this last inequality, weakened to $c=113/5000$, with $89/96$ of the 20-spin auxiliary inequality. This gives
$$
A+\frac{1911}{2000}(R+R^*)\succeq D/48000.
$$

One physical application uses phase changes that preserve the occupation pattern. In each input state flip the sign of the occupied component of dimer $i$ with probability $89/4000$ per dimer, by applying the local unitary $I-2Q_i$. The random choices may be correlated, provided the distribution is independent of the state and has those marginals. Every term of $R+R^*$ changes exactly one occupation and acquires just its corresponding sign. The mean energy of the resulting ensemble for the physical Hamiltonian exceeds the dimer reference by at least $\langle D\rangle/48000$. Equivalently, the operator bound holds with a separate multiplier in $[-1911/2000,1911/2000]$ for the off-diagonal terms at each target dimer, by convexity over independent choices of signs applied to the displayed inequality. This improves the sufficient phase-flip probability in the [earlier argument](../problem-98-continuation/parity.md#independent-local-phase-flips). It does not impose phase changes on the physical problem.

## A finite-volume test

For the chosen auxiliary inequality let $W=A-\kappa D$. In any pure or mixed state with positive mean $D$, assign pattern $s$ the weight
$$w_s=\langle W P_s\rangle/\langle W\rangle,$$
where $P_s$ projects onto that precise set of occupied dimers. These are positive-energy weights and can differ from ordinary occupation probabilities.

Consider a set of patterns $S$ in which no two members differ at just one dimer. Either parity of the triplet count is an example. Write $p=\sum_{s\in S}w_s$.

* With the 20-spin inequality, $p\ge 2/3$ implies $\langle K\rangle\ge (9/5000)\langle D\rangle$.
* With the 18-spin inequality, $p\ge 7/10$ implies $\langle K\rangle\ge (9/2000)\langle D\rangle$.
* With the interpolated inequality, $p\ge 81/125$ implies $\langle K\rangle\ge\langle D\rangle/48000$. Here $W=A-D/48000$.

Thus any strictly lower-energy state must assign more than $44/125$ of the last set of weights to **each** parity. These tests have no size or density limit.

To prove this, take the inverse square root of $W$ on the complement of the vacuum, and zero on the vacuum. The operator $C=\rho W^{-1/2}(R+R^*)W^{-1/2}$ is a self-adjoint contraction. One sign follows from the certificate, the other from conjugating by $(-1)^D$. Let $P=\sum_{s\in S}P_s$. Then $PCP=0$. Purify the state and normalize $W^{1/2}\psi$. Its squared norm in $P$ is $p$. In the two directions of this vector's $P$ and $1-P$ components the compression of $C$ has entries $0,z,\bar z,y$ in row order. Positivity of $I\pm C$ gives $|z|^2\le 1-|y|$. Its expectation has magnitude at most
$$2\sqrt{p(1-p)}\sqrt{1-|y|}+(1-p)|y|\le 2\sqrt{p(1-p)}$$
for $p\ge1/2$, since $\sqrt{1-u}\le1-u/2$. Cases with one component zero follow directly. At the stated thresholds the final bound is below $\rho$. Undo the normalization to obtain the claims.

## A restriction on the imbalance between any two sets of dimers

Assign an arbitrary sign $\epsilon_i\in\{-1,1\}$ to each dimer and let $L_\epsilon=\sum_i\epsilon_i Q_i$. The choice can vary with the box. All signs positive gives the ordinary triplet count. Taking opposite signs on even and odd layers gives the difference in triplet populations between the two sets of layers.

Consider any sequence of states with $\langle D\rangle\to\infty$. There is no positive-density assumption. Suppose the support of the signed count $L_\epsilon$ in each state has no run longer than $k$ consecutive integers. Arbitrary spatial arrangements and spin entanglement are permitted. Then

$$
\liminf\frac{\langle K\rangle}{\langle D\rangle}\ge
\kappa+\left(1-\frac{\cos(\pi/(k+1))}{\rho}\right)(49/400-\kappa)
\quad\text{if }\cos(\pi/(k+1))\le\rho.
$$

This gives a bound above $9/5000$ for $k=9$ using the 20-spin fragment, and above $9/2000$ for $k=7$ using the 18-spin fragment. In particular the interval from $-4$ to $4$ of the even-minus-odd imbalance is covered, even with unrestricted total triplet count. The earlier [three-count argument](../problem-98-continuation/three-sectors.md) used an undamped certificate at a smaller planar coupling and the ordinary total count. This result allows arbitrarily many triplets in one connected group. It gives no numerical finite cutoff in the mean occupation.

### Proof of the uniform limit

Write $R=\sum_i R_i$ where $R_i$ raises the occupation of dimer $i$. Replace $R$ by
$$
R_\epsilon=\sum_{\epsilon_i=1}R_i+\sum_{\epsilon_i=-1}R_i^*.
$$
Its Hermitian sum is unchanged and $[L_\epsilon,R_\epsilon]=R_\epsilon$. It is the sum of two local operators of degrees $+1$ and $-1$ with respect to the ordinary nonnegative $D$. Normalize with $D$, even if $L_\epsilon$ takes negative values.

For $M>2$ put $L=(D+M)^{-1/2}$, $X=L(W+M)L$ and $Y=\rho LR_\epsilon L$. Then $X$ lies between two fixed strictly positive scalar multiples of the identity. Conjugation of the certificate by $\exp(i\theta L_\epsilon)$ gives
$$X+e^{i\theta}Y+e^{-i\theta}Y^*\succeq0.$$

The norms of $[X,Y]$ and $[Y,Y^*]$ are $O(M^{-1})$ uniformly in the box and sign assignment. To see this, use the following locality estimate. Each of $W,D$ and the two homogeneous parts of $R_\epsilon$ and their adjoints is a sum of bounded local terms of bounded incidence. Each term and its adjoint kill the local vacuum. Their commutators have the same properties since only overlapping supports contribute. For any such sum $Z$, inserting the nonvacuum projector on each support on the left and right, bounding this projector by its local triplet count and applying Cauchy–Schwarz over the supports gives $\|P_m ZP_n\|\le C_Z\sqrt{mn}$. Here $P_n$ denotes total count $n$.

Use $X=I+L(W-D)L$. For homogeneous $U,V$ of count degrees $p,q$ in $\{0,1,-1\}$ the only block out of count $n$ in $[LUL,LVL]$ is the corresponding block of
$$
\frac{1}{\sqrt{(n+M)(n+p+q+M)}}
\left(\frac{UV}{n+q+M}-\frac{VU}{n+p+M}\right).
$$
Intermediate negative counts contribute zero. Subtracting the two terms with a common denominator leaves a commutator bounded by $O(n+2)$ and a denominator difference multiplying a product bounded by $O((n+2)^2)$. The stated uniform estimates follow. Polynomial approximation on the fixed positive spectral interval of $X$ now gives $\|[T,T^*]\|=o(1)$ for
$$T=X^{-1/2}YX^{-1/2}=\rho(W+M)^{-1/2}R_\epsilon(W+M)^{-1/2}.$$

The phase inequality and its translate by $\pi$ show $\|e^{i\theta}T+e^{-i\theta}T^*\|\le1$. Its first Fourier coefficient bounds $\|T\|\le1$. Average the $2m$-th power in $\theta$ for a fixed integer $m\ge1$. Only words containing $m$ copies of each factor survive. Reorder using the small commutator. Thus
$$\binom{2m}{m}\|T\|^{2m}\le 1+o(1).$$
First let $M\to\infty$, then $m\to\infty$. This proves $\limsup_M\sup_{\rm boxes}\|T\|\le1/2$.

Finally let $P^\epsilon_n$ project onto signed count $n$ and set $v_n=P^\epsilon_n(W+M)^{1/2}\psi$ in a purification. Since $[W,L_\epsilon]=0$ and $T$ raises the signed count by one, $\rho|\langle R+R^*\rangle|\le2\|T\|\sum_n\|v_n\|\|v_{n+1}\|$. On a run of length at most $k$, the adjacency matrix of a path has top eigenvalue at most $2\cos(\pi/(k+1))$ by its sine eigenvectors. The sum is therefore at most $\cos(\pi/(k+1))(\langle W\rangle+M)$. Divide by $\langle D\rangle$, take the limit inferior with $M$ fixed, and then let $M\to\infty$ using the uniform estimate and the bounds on $W/D$ on the nonvacuum space. This proves the claim.

## A necessary condition without any support restriction

Suppose $\langle D\rangle\to\infty$ and $\langle K\rangle\le0$ along a sequence of boxes. Define $a_n^2=\langle A P^\epsilon_n\rangle/\langle A\rangle$ with $a_n\ge0$. For every choice of signs, even one chosen separately for each state,
$$
\liminf \sum_n a_n a_{n+1}\ge 1911/2000,\qquad
\limsup\max_n a_n^2<59/200.
$$
This limits the share of the diagonal energy concentrated at a single imbalance to less than 29.5 percent in the limit. The weights here use $A$ itself.

For the first inequality use the interpolated certificate at $\rho=1911/2000$, dropping its positive right-hand side so that $W=A$. The preceding adjacent-count estimate applies without the path-length restriction. For fixed $M$ the sequence $\|v_n\|/\sqrt{\langle A\rangle}$ differs from $(a_n)$ in squared Euclidean norm by at most $M/\langle A\rangle$. This vanishes as the mean triplet count grows, so their adjacent-product sums differ by a vanishing amount. Since $-\langle R+R^*\rangle\ge\langle A\rangle$, the uniform norm bound for $T$ gives the first claim after taking $M\to\infty$. For any nonnegative unit vector $a$ with overlap $q=\sum_n a_n a_{n+1}$, telescoping from both ends and applying Cauchy–Schwarz yields
$$
2\max_n a_n^2\le\sum_n |a_{n+1}^2-a_n^2|\le
\sqrt{(2-2q)(2+2q)}.
$$
The second claim follows since $1-(1911/2000)^2<(59/200)^2$.
