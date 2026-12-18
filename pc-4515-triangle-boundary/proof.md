# A classical counterexample to the proposed W test and an exact radial boundary for the binary triangle

Denis Titov · Independent researcher · [PC-4515](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4515)

## 1. Answers

Use the notation of da Silva, Pozas-Kerstjens and Parisio ([arXiv:2503.16654v2](https://arxiv.org/abs/2503.16654), Appendices B–D). Only the observed law is required to have permutation symmetry.

**Theorem 1.** The proposed characterization fails even as a necessary condition for locality. A classical distribution with independent source sizes $(4,4,3)$ is declared nonlocal by the W test. The error persists on an open set. In particular, adding the GHZ and sign-flipped tests cannot make the proposed list correct.

**Theorem 2.** Sections 5–7 specify the exact classical boundary. At fixed interior mean it is a continuous radial graph with weights two and three on the centered moments. We give both finite lower and upper bounds with an explicit vanishing gap and a finite polynomial sign and univariate root formula for the graph itself. Section 8 distinguishes the relative boundary in the closed probability tetrahedron from the ordinary boundary. The finite formulas are large. They do not assume small symmetric hidden models or that the exposed surfaces of a few such models exhaust the boundary.

## 2. A rational model

Use three independent variables $\alpha,\beta,\gamma$, in that order, with laws
$$
 (16,15,16,1)/48,\qquad (16,15,16,1)/48,\qquad (1,1,1)/3.
$$
The following are **minus** probabilities, indexed by row and column in the displayed order. Entries are conditional probabilities, so any coins used by a party are private.
$$
 A^-_{\beta\gamma}=\begin{pmatrix}1&0&1\\0&0&1\\0&0&0\\1&1&1\end{pmatrix},\quad
 B^-_{\gamma\alpha}=\begin{pmatrix}1&0&0&1\\1&1&0&1\\0&0&0&1\end{pmatrix},\quad
 C^-_{\alpha\beta}=\begin{pmatrix}
 1/256&0&0&1\\0&31/225&1&0\\0&1&1&0\\1&0&0&0
 \end{pmatrix}. \tag{1}
$$
No shared permutation is performed. For each **individual** output string with $0,1,2,3$ minus signs, respectively, summing the 48 conditional product laws gives the mass
$$
 (706,\ 1759,\ 288,\ 65)/6912 .
$$
Here is a short check with common denominator 6912. A has minus probability $(2\cdot16+15+3)/(48\cdot3)$. For C the minus weights in the four columns, before summing over the third letter, are $17,271,496,16$ in units of $1/48^2$. Thus C has numerator $3\cdot800$, and AC has numerator $2\cdot17+271+3\cdot16=353$. Swapping the first two sources and interchanging the last two letters of the third exchanges A and B. The AB pair-minus numerator is $17^2+32+32=353$, grouping by the three values of $\gamma$. The triple-minus numerator is $(1+16+16)+16+16=65$ in the same grouping. The common single, common pair and triple minus probabilities are
$$
 p=\Pr(A=-)=25/72,\qquad q=\Pr(A=B=-)=353/6912,\qquad r=\Pr(A=B=C=-)=65/6912.
$$
Thus the observed coordinates are
$$
 (m,s,b)=(E_1,E_2,E_3)=(1-2p,1-4p+4q,1-6p+12q-8r)
 = (11/36,-319/1728,-943/1728). \tag{2}
$$

## 3. Four direct tests and the fifth obstruction

The W rejection rule requires simultaneous violation of (C4)–(C8) with the paper's applicability conventions. For (2) the following exact checks suffice.

* (C4) fails. The positive number $ms-b=30439/62208$ has square exceeding $(1-m)^2((1+s)^2-4m^2)$ by $166099/1679616$.
* (C5) counts as violated since $m<1/3$.
* The main polynomial of (C6) is $-352876931/5804752896$. Whether or not its extra conditions hold, this branch fails.
* The polynomial of (C7) is $-19875700005727/203119913336832$ and $m-s-b<29/27$.

The accompanying rational calculation evaluates the polynomials directly. For (C8) we exclude **every** model of (D1) with the required first two moments and a third moment at most $b$. This includes (B7), also at zero weights. It bypasses the high-degree critical-point system (D3), feasibility of its roots and any choices of numerical initial guesses.

### Eliminating the family

Use the plus tables of (D1), relabeling its third law as $(u,v,w)$ and its two free entries of the C table as $j,k$. Write the laws of $\alpha,\beta$ as $(x,y,1-x-y)$ and $(z,t,1-z-t)$. For clarity the **minus** tables corresponding to (D1) are
$$
 A^-=\begin{pmatrix}1&0&1\\0&0&1\\0&0&0\end{pmatrix},\quad
 B^-=\begin{pmatrix}1&0&0\\1&1&0\\0&0&0\end{pmatrix},\quad
 C^-=\begin{pmatrix}1-j&0&0\\0&1-k&1\\0&1&1\end{pmatrix}.
$$
Let the common single and pair minus probabilities be $p,q$ and the triple-minus probability be $r'$. Set $a=1-p$. Direct conditioning gives
$$
 p=uz+w(z+t)=ux+v(x+y),\quad q=uxz,\qquad r'=uxz(1-j).
$$
In particular $x,z>0$ when $q>0$. The AC and BC pair conditions give
$$
 q=r'+w[p-(1-z-t)(1-x)],\qquad
 q=r'+v[p-(1-x-y)(1-z)].
$$
For example, conditional on the last $\gamma$ letter, $A$ is minus on the first two rows. In the remaining row $C$ is minus precisely outside the first $\alpha$ letter. Eliminating $w(z+t)$ and $v(x+y)$ gives
$$
 (w-p)(a-x)=r'+p^2-q/x,\qquad
 (v-p)(a-z)=r'+p^2-q/z . \tag{3}
$$

Suppose $m=1-2p>0$, $a^2>p$, $0<q<ap^2$, as holds here. If $x\ge a$, the single probability forces $w\ge1-p/x>p$. The first left side in (3) is nonpositive while the right side is strictly positive. Thus $x<a$, and $z<a$ follows identically.

Put $h=(x+z)/2$, $P=xz$. Multiply the identities (3) by $a-z,a-x$, respectively, and add. Since $v+w=1-u$ this yields
$$
 2(a-h)(r'+p^2)=m(a^2-2ah+P)+q-\frac{q}{P}(a-2h)^2 . \tag{4}
$$
The right side increases with $P>0$ for fixed $h$. Use $P\le h^2$ and $0<h<a$ to get
$$
 r'+p^2\le \frac{m(a-h)}2+\frac{q(3h-a)}{2h^2}. \tag{5}
$$
Equivalently, if $\mathcal P_{r'}$ is the cubic below with $r'$ in place of $r$, then
$(a-h)\mathcal P_{r'}(h)=-(h-x)^2[mh^2+u(a-2h)^2]$.
This envelope holds even when the two free output probabilities are unrestricted in $[0,1]$.

At fixed $p,q$, reaching the proposed side $E_3'\le b$ requires $r'\ge r$. But (5) would imply
$$
 \mathcal P(h)=m h^3+[2(r+p^2)-ma]h^2-3qh+aq\le0.
$$
For (2) the following identity is strictly positive for all $h\ge0$.
$$
 \mathcal P(h)=(h-15/43)^2\left(mh+\frac{40667}{148608}\right)
       +\frac{2243}{4260096}h+\frac{1489837}{39567771648}>0. \tag{6}
$$
Thus (C8) fails if there is a feasible minimizing pair in (D4), and by its stated convention also if there is none. This finishes the rejection of the classical distribution. No assumption about (C3) is necessary.

## 4. A stability lemma and an open set of counterexamples

For possibly asymmetric outputs $O_i$, write $m_i=\mathbb E O_i$, $C_{ij}=\mathbb E[(O_i-m_i)(O_j-m_j)]$, $T_0=\mathbb E\prod_i(O_i-m_i)$. For symmetric data use
$$
 C=s-m^2,\qquad T=b-3ms+2m^3 .
$$
These are coordinates, with inverse $(m,s,b)=(m,m^2+C,m^3+3mC+T)$. A joint binary law is fixed by these moments and the equalities of single and pair moments, by the expansion on sign products.

**Lemma.** Given any local model, a symmetric target $(m,C,T)$ with $|m|<1$ and $0\le\lambda\le1$, define
$$
 D=\max_i|m_i-m|+2\sqrt{\max_{i<j}|C_{ij}-C|}
       +\sqrt[3]{|T_0-T|}.
$$
If $\lambda D\le (1-\lambda)(1-|m|)$, then $(m,\lambda^2 C,\lambda^3 T)$ is local.

**Proof.** Given the sources one may work with conditional output means $X_i\in[-1,1]$, since all mixed moments with distinct indices factor conditionally. Use the new means
$$
 m+\lambda(X_i-m_i)+N_i.
$$
To make $N_i$, add two independent fair signs $U_{ij},V_{ij}$ on each edge $ij$, independent across edges and of all old sources. Include a multiple of $U_{ij}$ at each endpoint, with absolute coefficient $\lambda\sqrt{|C-C_{ij}|}$ and product of signs chosen for $C-C_{ij}$. At vertex $i$ also include the product of the two incident $V$ signs with absolute coefficient $\lambda \sqrt[3]{|T-T_0|}$, choosing the three coefficient signs for the desired triple difference. Zero coefficients need no sign choice.

The noises have zero means, pair moments $\lambda^2(C-C_{ij})$ and triple moment $\lambda^3(T-T_0)$. Indeed only a matched pair of $U$ signs survives in a pair, and only the product of the three $V$ terms survives in the triple. Mixed terms with the old centered means vanish by independence and centering. The new means are bounded in absolute value by $\lambda+(1-\lambda)|m|+\lambda D\le1$, so private coins realize them. Every added variable is local to one edge. This proves the lemma.

**Strict interior.** With a symmetric starting model and $\lambda<1$, the contracted point lies in the ordinary interior. For any nearby desired mean $\tilde m$ and centered moments $\tilde C,\tilde T$, keep the original scaling $\lambda$ on $X_i-m$ and use the same sign construction directly for $\tilde C-\lambda^2 C,\tilde T-\lambda^3 T$. The cost
$$
 |\tilde m-m|+2\sqrt{|\tilde C-\lambda^2 C|}+\sqrt[3]{|\tilde T-\lambda^3 T|}
$$
may be as large as $(1-\lambda)(1-|m|)$. This also covers $\lambda=0$.

In (1) independently replace each output with probability $1-\lambda$ by a fresh sign of the same mean. This realizes the contraction. The rejection in Section 3 is strict and stable under small changes. In (6), hold $h_0=15/43$ fixed and match the coefficients of
$$
 (h-h_0)^2(mh+d)+j_1h+j_0.
$$
For the cubic, the required conditions are just positivity of $d=2(r+p^2)-ma+2mh_0$, $j_1=2dh_0-mh_0^2-3q$, $j_0=aq-dh_0^2$. All are strict at (2). Thus for $\lambda<1$ sufficiently close to one, the model is an interior local point with an open neighborhood rejected by the W test. For a specific interior point the rational checks use $\lambda=999/1000$, keeping $p$ and replacing
$$
 q\longmapsto p^2+\lambda^2(q-p^2),\qquad
 r\longmapsto p^3+3p\lambda^2(q-p^2)+\lambda^3(r-3pq+2p^3).
$$

## 5. Exact radial boundary

Let $K$ denote the local symmetric region. To make the formulas self-contained, we use a conservative finite representation. Attach each private random seed to a different incident source, ignored at its other endpoint. This makes all responses deterministic without changing independence. When replacing the law of $\alpha$, the eight conditional output masses at a fixed letter of $\alpha$ satisfy normalization and a fixed marginal for $A$. Their affine dimension is at most six. Their mean can be written as a combination of at most seven actual columns by Carathéodory. For completeness, a bounded random vector has its mean in the closed convex hull of its range. If in the relative interior it is already in the convex hull, by approximating a surrounding simplex. At a relative supporting plane containing the mean, the vector lies in that plane almost surely. Restrict to this event and induct down in dimension. Take columns from a full-measure set where the sections are defined. Repeat for each remaining law. Thus seven letters per edge suffice, padding with zero masses. Conversely any such tables give a model. In particular $K$ is compact by finite union and intersection with the symmetry equalities. No optimal cardinality claim is needed.

Use directions $(c,t)$ with $\max(\sqrt{|c|},\sqrt[3]{|t|})=1$. For every $-1<m<1$ the graph is
$$
 \boxed{(m,s,b)=(m,m^2+\rho^2 c,m^3+3m\rho^2 c+\rho^3 t)}. \tag{7}
$$
Here $\rho=\rho(m,c,t)$ is specified numerically by certified brackets in Section 6 and exactly by a finite root selection in Section 7. It lies in $[(1-|m|)/3,2]$. The region consists of the same points with $0\le v\le\rho$ in place of $\rho$, and the deterministic endpoints $(\pm1,1,\pm1)$.

Indeed the zero-centered point is a product law. Apply the lemma to this law, using directly the sign corrections of cost $2v\sqrt{|c|}+v\sqrt[3]{|t|}$, to get the lower bound. The upper bound follows from $|C|\le1$ and $|T|\le8$. A largest feasible radius exists by compactness. Every smaller radius is in the ordinary interior by strict contraction, and every larger one is infeasible. This proves the ordinary boundary assertion including the endpoints, where a sign of mean $\pm1$ is forced.

The radius is continuous on this parameter domain. Upper semicontinuity follows by compactness and lower semicontinuity by strict interior at every smaller radius. More explicitly, for data $(m,c,t)$ and $(m',c',t')$ let
$$
 E=|m-m'|+4\sqrt{|c-c'|}+2\sqrt[3]{|t-t'|}.
$$
By the lemma at radius $\rho\le2$,
$\rho(m',c',t')\ge\rho(m,c,t)(1-|m'|)/(1-|m'|+E)$.
The reverse estimate follows by exchanging the inputs.

## 6. Finite two-sided brackets without a symmetry assumption on the tables

For any integer $n\ge1$ take **all** triples of binary $7\times7$ tables and three seven-letter laws with masses multiples of $1/n$. Compute their possibly asymmetric moments by summation. Put
$$
 \delta_n=21/n,\quad \eta_n=\delta_n+2\sqrt{3\delta_n}+\sqrt[3]{13\delta_n}.
$$
For each grid model use $D$ from Section 4 with target $(m,v^2c,v^3t)$. Take $U_n$ to be the largest $v\in[0,2]$ with $D\le\eta_n$ for at least one grid model. Only univariate tests are involved. For example one may split at signs and maxima and isolate real roots with sign checks on the original radicals. Then
$$
 \frac{1-|m|}{1-|m|+\eta_n}\,U_n\le\rho\le U_n. \tag{8}
$$
To see the upper bound, round each law of a maximizing model preserving total mass by rounding up the largest fractional parts after flooring. The product law changes by at most $21/n$ in $\ell^1$ by telescoping. Raw moments change by at most $\delta_n$, covariances by at most $3\delta_n$, and the centered triple by at most $13\delta_n$ by expanding it as one raw triple minus three mean-pair products plus twice the product of means. This provides a grid point even at the true radius. The lemma with $\lambda=(1-|m|)/(1-|m|+\eta_n)$ gives the lower bound and corrects any failure of exact symmetry on the grid. Thus both bounds converge, with gap at most $2\eta_n/(1-|m|+\eta_n)$.

## 7. A finite root formula for the boundary

Here we give a second specification, requiring no limit of grids, search over hidden parameters, or test for when to stop refining. We adapt the trace method of [PC-11107](https://github.com/OpenRSI-Foundation/physics-commons/issues/2817). We repeat the needed argument and permit strict signs.

### Finite sign rule

For a polynomial $G$ in $n$ variables $X$ with $\deg G\le d$, and a positive perturbation parameter $z$, let $M_i$ be matrices built on the monomials $X^e$, $0\le e_j<d$. Column $e$ is the remainder of $X_i X^e$ on using
$$
 X_j^d\ \mapsto\ -z^{-2}\partial_jG . \tag{9}
$$
Take the first eligible $j$ at each step. Each replacement lowers degree, so at most $n(d-1)+1$ rounds along any branch suffice. The remainder is unique. For two different eligible indices one can perform both replacements, keeping the other original factor until its turn, with the same product in either order. Degree induction gives equality of complete reductions. Thus multiples of the relations reduce to zero, and the monomials give a basis of the quotient by $\partial_jG+z^2X_j^d$. The matrices are multiplication there.

For an additional polynomial $H$ (which may depend on $z$), define
$$
 B(H)_{ef}=\operatorname{Tr}\left(M^{e+f}H(M)\right),\qquad
 \mathcal S(H)=V(\det(LI-B(H)))-V(\det(-LI-B(H))).
$$
Here $V$ counts variations of coefficient signs in descending powers of $L$ ignoring zeros, and $M^e=\prod_i M_i^{e_i}$. For sufficiently small $z>0$ use the first nonzero coefficient in **increasing** powers of $z$ for each sign, with zero for an identically zero Laurent polynomial. Only finitely many Laurent terms arise by (9).

For fixed $z>0$ this signature counts the signs of $H$ summed over the distinct real zeros of the perturbed equations. To recall why, the quotient complexifies into local algebras at its finitely many points. Multiplication in one such algebra has trace its dimension times evaluation, since the remaining part is nilpotent. Thus the trace form factors through evaluation, surjective onto the product of residue fields by interpolation. A real point contributes one sign when the value is nonzero. A complex conjugate pair gives a real form proportional to $\operatorname{Re}(H(\zeta)ab)$ on complex scalars $a,b$, which has opposite signs or vanishes. Multiplicities supply positive factors only. Finally both characteristic polynomials are real-rooted by symmetry, so Descartes' variations count positive and negative eigenvalues exactly. Indeed after discarding zero roots the two variation bounds sum to at most the remaining degree, checking the gap between each two nonzero coefficients. This proves the rule including singular cases.

### Model polynomials and endpoint selection

For each triple of deterministic sign tables $A,B,C_*$ of size seven use three blocks $X=(X_1,X_2,X_3)$ of seven real variables each. Set
$$
 Y_{ijk}(X)=\sum_{\alpha,\beta,\gamma=1}^7
 {\bf1}_{(A_{\beta\gamma},B_{\gamma\alpha},C_{*\alpha\beta})=(i,j,k)}
 X_{1\alpha}^2X_{2\beta}^2X_{3\gamma}^2 ,
$$
$$
 P_{ijk}=\frac{1+m(i+j+k)+s(ij+jk+ki)+bijk}{8},
 \qquad G=\sum_{l=1}^3(\|X_l\|^2-1)^2+
 \sum_{i,j,k=\pm1}(Y_{ijk}-P_{ijk})^2.
$$
This $G$ is nonnegative, coercive, of degree at most 12. Use $n=21,d=13$ in (9). The membership test on $(m,s,b)$ is
$$
 \boxed{\text{some table triple has }
        \mathcal S(z-G)+\mathcal S((z-G)^2)>0} . \tag{10}
$$
For fixed small $z$ this counts twice the number of real critical points of $G+z^2\sum_i X_i^{14}/14$ with $G<z$, with $i$ now indexing all 21 coordinates. If $G=0$ somewhere, evaluating the perturbed objective there gives $O(z^2)$, so its global minimizer qualifies. If there is no zero, the positive minimum of $G$ excludes such points for all small $z$. Zero of $G$ is exactly a realization by the given tables. This proves (10).

Collect **all** coefficients in $z,L$ of the two determinants per table in (10), as polynomials in $(m,s,b)$. Call the finite list $\mathcal L$. To calculate (7), substitute
$$
 s=m^2+v^2c,\qquad b=m^3+3mv^2 c+v^3t
$$
with $m,c,t$ fixed. Discard univariate polynomials identically zero for purposes of finding roots only. Form the list of all distinct real roots in $[0,2]$ of the remaining nonconstant polynomials, together with $0,2$. Then

**$\rho$ is the largest entry on this list passing (10).**

All zero coefficients are retained as zero when applying (10). Indeed the signs are constant on each intervening open interval. A last feasible point exists by compactness and can only be a listed entry. This specifies the whole graph by finite operations on univariate roots and signs, including at every degree drop. The size $13^{21}$ of even one trace matrix cautions against direct numerical use.

## 8. Relative boundary in the physical domain

Let $\mathcal D=\{P_{ijk}\ge0\}$. For the boundary relative to $\mathcal D$ take precisely the **closure of the part of (7) with all $P_{ijk}>0$**. To prove this, the full-support part of the graph is relative boundary by radial increase. Conversely, approach a relative boundary point by nonlocal physical laws. They may be chosen strictly positive by openness of nonmembership and a small admixture of the uniform distribution at the level of probability vectors. Contract each along its own ray to its last local point. The resulting graph points have full support since the contraction has positive probability of refreshing all three signs. For a limit with $|m|<1$, continuity of the graph shows they converge to the original boundary point (a point with $C=T=0$ would be interior). If $|m|=1$, convergence follows from the fixed single means tending to a deterministic sign. The two deterministic endpoints are indeed relative boundary. Nontrivial mixtures of the two constant triples are nonlocal and approach both. After absorbing private coins, agreement of A and B forces a common function of $\gamma$ alone by conditional independence, and C is independent of it.

Here is an optional finite sign prescription for this closure, including on the faces. Work in the three coordinates $(m,s,b)$. Drop polynomials of $\mathcal L$ that vanish identically in these three variables, treating their signs as zero. Enumerate all strict sign assignments to the others that make (10) fail. For each, let $g_i$ be the correspondingly signed polynomials together with the eight probabilities, all required strictly positive. The union of these open sets is dense in the full-support nonlocal region because finitely many nonzero polynomials cannot vanish on an open set.

For a tested point $y\in K$, append $g_0(X)=\tau^2-\|X-y\|^2$ for $\tau>0$ to each list, with $X\in\mathbb R^3$. Use (9) with $G=-\prod_{i\ge0}g_i$ and any odd $d>\deg G$, and calculate
$$
 \sum_{e\in\{1,2\}^{\#g}}\mathcal S\left(\prod_i g_i^{e_i}\right). \tag{11}
$$
Take first nonzero signs in $z$ first, then in $\tau$, meaning the first nonzero power of $z$ whose coefficient is not the zero polynomial in $\tau$, then the first nonzero power of $\tau$ in it. Accept as relative boundary if (11) is positive for some list.

Indeed, for each fixed $\tau>0$ and small $z$, the sum counts the real critical points satisfying all the strict signs with weight $2^{\#g}$, since $\operatorname{sign}(g)+\operatorname{sign}(g)^2$ selects positivity. If the open set inside the ball is nonempty, $G$ is strictly negative somewhere there and zero on its boundary. For small $z$, the minimizer of $G+z^2\sum_i X_i^{d+1}/(d+1)$ on its compact closure lies in the open set. The converse follows from the count itself. The ordered coefficient test captures all sufficiently small radii. Since there are finitely many lists this gives exactly contact with the physical complement. This completes the relative-boundary formula.
