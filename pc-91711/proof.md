# A uniform top interval and conditional decompositions at the sharp multiqubit power

Denis Titov · [PC-91711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91711) · Partial result

## 1. Results and inputs

Use bits. Let $a=\alpha_W=\ln 2/[-\ln h_2((2-\sqrt2)/4)]$, $f(x)=h_2((1-\sqrt{1-x})/2)$, $F=f^a$ and $G(t)=\lfloor t\rfloor+(t-\lfloor t\rfloor)^a$. For a pure cut with $m,n$ physical qubits write $s=S(A)$, $e_{ij}=E_F(A_i:B_j)$, $c_{ij}$ for pair concurrence and $Y=\sum e_{ij}^a$. Call a cross edge positive if $c_{ij}>0$.

**Theorem 1.** If $m=n$ and $s\ge m-1/100$, then $Y\le G(s)$, with no assumption on the Schmidt vectors. Equality requires a product of $m-1$ Bell pairs and a pure pair of entropy $s-m+1$, up to single-site unitaries and pairing. These states attain equality. The width is independent of $m$.

More generally if all one-site Bloch lengths on both sides are at most $3/25$, every vertex with at least two positive cross edges has incident score strictly below $493/500$. For $m=n$ in this local regime, $Y\ge m-7/500$ implies that the positive graph is a perfect matching, with squared overlap at least $1-(m-Y)$ with some product of Bell pairs.

**Theorem 2.** For arbitrary cuts the target holds under the conditional decomposition in §5, including a register readable in a conditional orthogonal basis with arbitrary probabilities, arbitrary encodings inside each binary block and arbitrary purifying vectors on the other side. There is also a sufficient entropy test on just one marginal in §6. These conclusions cover cuts away from the top interval.

The question is [Li's formulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/17972) of the conjecture on p. 4 of [Dong, Aziz, Song, Ye and Wang](https://arxiv.org/abs/2612.28570), called D below. D prove the general square, the sharp focal inequality, the pure four-qubit case and the Schmidt-rank-two case. Their one-side-unitary paired construction allows independent pair spectra. Here a square cut in the top interval can have arbitrary spectra and bases. Conditional spectra below need not factor. The [related work by Fei Chen](https://doi.org/10.5281/zenodo.25719890) concerns higher-order tangles according to its abstract. The present question counts only pair EOFs across a cut.

We use the following inputs from preprints, with the same qubit conventions as D.

* By D §S1 and §S3, $e=f(c^2)$, the sum of squares of incident concurrences is at most one, $34/25<a<11/8$, and $x f'(x)/f(x)$ is decreasing. For a qubit versus a register the incident EOF vector has $\ell_a$ norm at most the EOF across that cut (D Theorem 1). For any pure state of Schmidt rank at most two the norm of the **entire** cross-pair vector is at most the cut entropy (D §S5.1).
* The sum of the EOFs on disjoint physical pairs is at most the global EOF. This uses the two-qubit-factor strong superadditivity theorem of [Dong, Song, Ye, Adesso and Wang, Theorem 1](https://arxiv.org/abs/2611.40180), iterated on the matching as in D (S61). This is a literature dependency of the matching conclusion. The row gap itself and §§5–6 do not use that superadditivity theorem.

For any list $0\le u_l\le1$ with $\sum u_l\le s$, convexity gives $\sum u_l^a\le G(s)$ by moving mass between fractional terms until at most one is left. Strict convexity requires this concentration in case of equality and the full budget when $s$ is at most the number of slots. The same allocation applied to $e_{ij}^a$ proves the corresponding inequality for each larger power once proved at $a$.

## 2. From concurrence to competing Bell projections

Put $d=3/25$. For any positive pair of qubits of Bloch lengths at most $d$ there is a Bell projection $P$ on the pair whose probability satisfies
$$
 p\ge\max\{c,(1+c-d)/2\}. \tag{1}
$$
Indeed in the concurrence-exposing local bases of D (S65), with diagonal populations $u=\rho_{00,00},v=\rho_{11,11}$, one has $c=2|\rho_{01,10}|-2\sqrt{uv}$. Use the phase-aligned Bell vector in the other two coordinates. Then $2p=1+c-(\sqrt u-\sqrt v)^2$, and $(\sqrt u-\sqrt v)^2\le |u-v|\le d$ by the two local $z$ components. Also $c\le 1-u-v-2\sqrt{uv}$ by positivity. This proves both estimates.

For projections $P,Q$ on distinct pairs incident to the same qubit (identities on all other sites), $PQP=P/4$ and $QPQ=Q/4$. In fact projecting on the first Bell state leaves the shared qubit maximally mixed and independent of the next. For $l$ such projections the norm of the sum is at most $1+(l-1)/2$. To see this, add vectors from their ranges. Pairwise inner products have modulus at most half the product of norms. Cauchy–Schwarz bounds the squared norm of this addition map by $1+(l-1)/2$, and the map times its adjoint is the projection sum. Hence for any $l$ positive neighbors
$$
 \sum_{j=1}^l c_j\le 1+ld. \tag{2}
$$

For two projections one can do better when $p$ is large. In a purification decompose the unit state along $P$ and $1-P$. The norms of $QP$ and $Q(1-P)$ are $1/2,\sqrt3/2$ respectively. Thus
$$
 \Pr(Q)\le(\sqrt p/2+\sqrt{3(1-p)}/2)^2.
$$
If $c$ is the largest concurrence and $c\ge .55$, the right hand side decreases for $p\ge c$, and the second concurrence, if positive, satisfies
$$
 c_2\le 1/2+d-c+\sqrt{3c(1-c)}. \tag{3}
$$
In particular $c<.96$ when a second edge exists. This uses strict positivity of the second edge when invoking (1).

## 3. The uniform row gap

Order the incident concurrences decreasingly. Use $g(t)=F(t^2)/t^2$ for $t>0$, $g(0)=0$. It increases up to at least $.62$ since $a x f'(x)/f(x)>1$ at $x=.62^2$ and the elasticity decreases. The endpoint check is included below. If $c\le .55$, the incident score is at most $g(.55)<.986$ by the sum-of-squares bound.

Suppose a second positive edge exists and $.55\le c<.96$. For $L\le c\le U$ equations (2), (3) and ordering give the simultaneous bounds
$$
 c_2\le b=\min\{U,.62,1+2d-L,1/2+d-L+\sqrt{3L(1-L)}\},\quad
 c_3\le z=\min\{b,(1+3d-L)/2\}.
$$
Use $c_3=0$ if absent. The square root decreases here. It is safe to round $b$ up within $[.1,.62]$ (raise smaller values to $.1$), then compute $z$ using that enlarged bound and round it up, keeping $z\le b$. The row score is at most
$$
 F(U^2)+ b^2 g(b)+(1-L^2-b^2)g(z). \tag{4}
$$
Indeed all edges after the first are charged at rate $g(z)$ per squared concurrence, except that up to $b^2$ is charged the higher rate $g(b)$. In particular this does not require monotonicity of $g$ near one.

**Integer verification of (4).** [check.py](check.py) covers the 820 closed intervals of length $1/2000$ between $.55$ and $.96$. In units of $10^{-6}$ upper ceilings are 985337 for the small case and 981874 for (4), both below 986000. The script checks $L^2+b^2\le1$ in every rounding box. Here are the error directions so the finite calculation can be reproduced independently.

1. Expand $f(x)=1-\sum_{j\ge1}(1-x)^j/[2j(2j-1)\ln 2]$. Stop at 500 and round down each subtracted contribution with $\ln 2$ replaced by $.693148$ from above. The power recurrence and divisions before subtraction use floors on a scale of $10^{14}$. Bound $F$ above by raising that upper entropy to $34/25$, using integer powers and bisection at resolution $10^{-9}$.
2. For monotonicity at $.62^2$ use 32 terms with the same sign in both the upper bound for $f$ and the lower bound $2\ln 2\,f'(x)\ge\sum_{j=0}^{31}(1-x)^j/(2j+1)$. The script bounds $\ln 2$ by the series for twice the inverse hyperbolic tangent of $1/3$.
3. All other operations are rational with an upper integer square root in (3). The comparison uses inclusive endpoints and an upper bound on the whole interval.

## 4. End of the balanced proof

If $Y\ge m-.014$ and the local length condition holds, every row and column scores at least $.986$ because every other one scores at most one by focal monogamy. Consequently every vertex has exactly one positive edge. A matching costs at most $s$ by Theorem 1 of the two-qubit-factor reference, so allocation proves $Y\le G(s)$. The Bell tests in (1) on matched pairs commute. Since $c\ge f(c^2)\ge e^a$ (D §S3.2), their joint success is at least $1-\sum(1-e^a)=1-(m-Y)$. Their product is rank one, proving the overlap assertion.

When $s\ge m-.01$, every single-site entropy on either register is at least $.99$ by subadditivity. The first term of the entropy series implies a Bloch length at most $\sqrt{.02\ln 2}<d$. Also $G(s)\ge m-.01a>m-.014$. A score below the matching threshold therefore already satisfies the desired inequality. Equality above it forces the stated EOF list. Unit EOF means a pure Bell pair by (1) with $c=1$, and each pure pair factors out. Purity leaves the final two qubits pure. Conversely the indicated products attain the bound. This also handles one qubit per side.

## 5. A conditional block construction for either side

Use a fixed sequence of disjoint physical blocks. Each step removes a block on one side of the remaining cut and assigns to that step **all** pairs joining that block to the still present opposite register. Earlier assigned pairs are left out. Bases and outcome probabilities may depend on the past. Require the following at each positive-probability node, whose residual state is pure.

* With $D$ the next block, $R$ the rest of its side, the marginal on that side is
$$
 \rho_{DR}=\sum_{b=0,1}p_b |u_b\rangle\langle u_b|_D\otimes\sigma_{R,b}
$$
for orthonormal block vectors. Measure in this basis and remove $D$. Unoccupied directions have zero probability.
* After the fixed sequence, the remaining pure cut has Schmidt rank at most two at every leaf. Include all remaining pairs as a final group.

Then $Y\le G(s)$. Indeed the group's pair vector at the node has norm at most $h_2(p_0)$ by D §S5.1 applied to $D$ against **all** its complement, followed by restriction to the assigned pairs. The purity of the child states and the displayed block form give the identity
$$
 s_{\rm node}=h_2(p_0)+\sum_b p_b s_b.
$$
At the last group charge the full leaf entropy, at most one. Earlier measurements when averaged leave each later pair unchanged. By convexity of EOF and Minkowski, the norm for each group in the original state is at most the mean charge at that depth. These charges lie in $[0,1]$ and sum to $s$. Allocation proves the claim. The group partition must be common to all paths in this proof.

For example put probabilities $(4,3,2,1)/10$ on four Schmidt vectors on one side obtained by reading two binary blocks in order. Each logical bit may be encoded using two arbitrary orthogonal multi-qubit vectors, with the second encoding depending on the first bit. On the other side take any orthonormal four vectors. The rank is four and the probabilities cannot be permuted into a product of two binary laws (none of the three complementary products agree). The construction works with more bits and arbitrarily large ranks. In particular Schmidt spectra need not be spectra of independent entangled pairs.

## 6. A marginal certificate with coherence and its limitation

Given just $\rho_A$, for each $i$ independently choose a rank-one measurement of the remaining $A$ sites, producing qubit conditionals $\tau_{iy}$ of probabilities $p_{iy}$. Put
$$
 r_i=\sum_y p_{iy} S(\tau_{iy}).
$$
Then $Y\le\sum_i r_i^a\le G(\sum_i r_i)$. Indeed each measurement gives a pure ensemble on $A_i B$. Apply focal monogamy and convexity as above. In particular $\sum_i r_i\le S(A)$ suffices, for **every purification**, without a shared measurement basis. In a fixed product basis one can use the simpler upper bound $r_i\le H(X_i\mid X_{-i})$ on the measured distribution by dephasing the last qubit.

This gives full-dimensional examples. On three qubits put probability $7/32$ on each even word and $1/32$ on each odd word. The three conditional entropies sum to $3h_2(1/8)$, strictly less than the marginal entropy $2+h_2(1/8)$. The strict test persists on a neighborhood including nondiagonal matrices. Taking independent copies gives larger examples and arbitrary purifying bases are still allowed.

The sum-of-charges strategy alone is insufficient. For the four-site one-excitation state with equal amplitudes, split two versus two, every cross concurrence is $1/2$ by direct two-site reduction. Either orientation of the row partition would need at least $2\cdot 2^{1/a} f(1/4)>1$ total row norm although $s=1$. Indeed $2^{1/a}=1/f(1/2)$ and strict concavity gives $2f(1/4)>f(1/2)$. The rank-two result covers that state. This is an obstruction to that particular sufficient test, not a violation of the conjecture.

The arbitrary-cut claim outside these criteria remains open here. The finite verification in §3 concerns only scalar inequalities. It supplies no independent review of the cited preprints.
