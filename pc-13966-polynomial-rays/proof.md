# A single graph template for all integer multiples of a chromatic root

## 1. Statement

**Theorem.** Fix a noninteger algebraic integer $\alpha$ whose real conjugates, if any, are all greater than 1. There exist an integer $R\ge0$, finitely many fixed branch types, and polynomials $N_j(M)\in\mathbb Z[M]$, strictly positive at **every** integer $m\ge2$, with the following property.

Take a clique with $R$ distinguished vertices and $\sum_j N_j(m)$ more vertices called markers. Join an apex $v$ to the distinguished vertices. At each of the $N_j(m)$ markers of type $j$, join that marker to $v$ by a fixed positive number of internally disjoint paths of the same length at least two. Interiors are disjoint across all paths. In a given type either all interior vertices are also joined to all $R$ distinguished vertices or none are. There are no other edges. The resulting graph $H_m$ satisfies
$$
                        P_{H_m}(m\alpha)=0 .
$$
In particular deleting the clique leaves a subdivided star. The number of vertices is a single polynomial in $m$. The template and the polynomial degrees may depend on $\alpha$.

This covers PC-13966. The chromatic polynomial is monic integral. Its noninteger real roots exceed 1: negativity is excluded by deletion-contraction with sign $(-1)^{|V|}$, and on $(0,1)$ the sign is $(-1)^{|V|-c}$ for $c$ components. For the latter start with forests, then delete and contract a cycle edge, preserving the component count and simplifying parallel edges. Thus every real conjugate of a noninteger chromatic root exceeds 1. For $m=1$ keep the given graph. For integer roots $a\ge0$ take $K_{ma+1}$.

**Prior results.** See [Cameron and Morgan, Conjecture 1.2](https://arxiv.org/abs/1610.00424) and [Bohn, Theorem 1 and Proposition 2](https://arxiv.org/abs/1108.2808). The yes/no conclusion is already in [Qin and Zhang, Theorem 6 and Corollary 9](https://arxiv.org/abs/2612.25865) and [Khrulev, Chapter 8](https://aixiv.online/pdf/2612.08528). We use the clique summation, path ratios, positive-cone idea and inverse powers familiar from Qin and Zhang §§2–5. Our addition is simultaneous realization on the whole integer ray from 2 by one list, one shared excluded palette and **polynomial** multiplicities. A key issue is preserving nonnegativity upon clearing denominators, including at the exceptional small integers.

## 2. Counts in the number field

Put $K=\mathbb Q(\alpha)$ of degree $d$, with $V=K\otimes_{\mathbb Q}\mathbb R$ viewed in all conjugate coordinates (complex coordinates paired by conjugation). Write $\alpha_i$ for these distinct conjugates. For $q=m\alpha$, a path with $\ell\ge1$ interior vertices has effective palette $p=q$ or $q-R$, because neither terminal uses a distinguished colour. For equal versus distinct prescribed terminal colours the ratio is
$$
  r_\ell(p)=1+\delta_\ell(p),\qquad
  \delta_\ell(p)=\frac{p}{(1-p)^{\ell+1}-1}.                  \tag{1}
$$
Indeed on a $p$-colour set the matrix with zeros on the diagonal and ones elsewhere has eigenvalues $p-1,-1$ on constants and their orthogonal complement. Its power $\ell+1$ gives distinct-terminal count $B_\ell=((p-1)^{\ell+1}-(-1)^{\ell+1})/p$, and the diagonal count exceeds it by the signed quantity $(-1)^{\ell+1}$. Counts are polynomial identities by first working with sufficiently many colours.

For a bundle of $a$ paths write $g=r_\ell(p)^a-1$. If the core size is $b=R+\sum_j N_j$, counting the ways to colour $v$ at fixed core gives
$$
 P_{H_m}(q)=(q)_b\prod_j B_{\ell_j}(p_j)^{a_j N_j}
       \left(q-R+\sum_j N_j g_j\right).                      \tag{2}
$$
The baseline counts $q-R$ choices and the correction for each marker changes just its own bundle. Each fixed graph gives an identity in the colour variable. It therefore suffices to make the parentheses zero in $K$.

For $p=m\alpha$ the denominators in (1) never vanish for $m\ge2$. Otherwise $1-m\alpha$ is a root of unity. All conjugates then satisfy $|m\alpha_i|<2$ (equality would give the rational conjugate $2/m$), contradicting the nonzero integral norm of $\alpha$. For $p=m\alpha-R$ any sufficiently large fixed integer $R$ works simultaneously. At real places $m\alpha_i-R$ is irrational. For nonreal places only finitely many $m$ satisfy $|m\Im\alpha_i|\le1$, and $R$ can put all those points strictly outside the unit circle centred at 1 after subtraction.

## 3. A full cone on the tail

We use two elementary facts.

* A real sequence $\sum c_j u_j^n$ with distinct unit complex numbers $u_j\ne1$ and some nonzero coefficients cannot be nonnegative up to a vanishing error as $n\to\infty$. Its Cesàro mean is zero, while the mean of its squared modulus tends to $\sum|c_j|^2$. Eventual lower bounds tending to zero would force the mean absolute value to tend to zero, hence also the mean square by boundedness.
* If no nonzero real linear functional is nonnegative on a family in $V$, some finite subfamily spans $V$ by nonnegative combinations. Take a finite subcover of the dual unit sphere by strict negativity sets and separate from the convex hull if zero is not in its interior. Equivalently for a finite list we need full rank and a strictly positive linear relation summing to zero. To see necessity express the negative of the sum of the columns in their cone, then add one to every coefficient. These two properties persist under small perturbations by correcting the relation on an invertible set of columns. Extra columns may always be appended to a full cone.

As $m\to\infty$ the unblocked single-path columns satisfy
$$
 m^\ell\delta_\ell(m\alpha_i)\longrightarrow -(-1/\alpha_i)^\ell . \tag{3}
$$
These limit columns, $\ell=1,2,\ldots$, have full cone. Otherwise write a nonzero real separating functional as $\sum_i c_i x_i$ with conjugate coefficients paired. Among indices with $c_i\ne0$ divide by the largest $|1/\alpha_i|$ raised to power $\ell$. The leading frequencies are distinct and none equals 1, since no $\alpha_i$ is negative real. The other terms vanish. This contradicts the first fact above.

Choose a fixed finite list of lengths giving a full cone in (3). By perturbation and positive column scaling, the unblocked columns alone have full cone for every integer $m\ge m_0$, where we may take $m_0\ge3$. This step is independent of $R$.

## 4. One common palette for the remaining integers

Fix $2\le m<m_0$, and write $q_i=m\alpha_i$. For each nonreal target index $i$ choose $c>0$ such that
$$
   \cos(c\Im q_i)<0,\qquad
   e^{c(q_j-1)}\text{ are distinct for all }j
   \text{ and nonreal at every nonreal place}.
$$
The first condition holds on an open interval and the exclusions remove only discrete sets for each of finitely many indices or pairs. With $\ell=\lfloor cR\rfloor$, (1) gives
$$
 R^\ell\delta_\ell(q_j-R)\longrightarrow -e^{c(q_j-1)}
$$
since $(1+(1-q_j)/R)^{\ell+1}\to e^{c(1-q_j)}$. Thus for all sufficiently large $R$, $r_\ell$ has modulus greater than 1 at the target, distinct values everywhere, nonreal values at nonreal places and values in $(0,1)$ at real places. Take a single integer $R$ large enough for all these finitely many requirements, all lengths positive, and Section 2. Freeze the corresponding lengths.

At this $m$ include the blocked bundles $r_\ell(q-R)^a-1$ for these choices of length and all $a\ge1$, together with all unblocked single paths. A nonnegative separating functional must vanish at all nonreal places. Otherwise target a nonreal index in its support and divide its value on these bundles by $\rho^a$, where $\rho$ is the largest modulus of $r_\ell$ on that support. Then $\rho>1$ and every leading frequency is distinct and nonreal. The subtracted constants vanish after normalization. Section 3 gives a contradiction.

If any real places remain in the support, use unblocked $\delta_L(q)$ as $L\to\infty$. All real $q_j>2$. The smallest supported $q_j$ dominates, since $\delta_L(q_j)\sim q_j (1-q_j)^{-L-1}$, and its sign alternates. This too is impossible. Take a finite sublist with full cone, and combine these lists for all exceptional integers with the tail list. Include also the $d$ unblocked types with $\ell=1$ and $1\le a\le d$. All types are now fixed.

## 5. A single polynomial relation with positive coefficients

Use the power basis of $K$ over $\mathbb Q$ to form the matrix $G(M)$ of all columns $g_j$ as rational functions in the indeterminate $M$. Its entries belong to $\mathbb Q(M)$ by field arithmetic, with representations regular at every integer $m\ge2$ (invert denominators using the multiplication matrix and its norm). It has full row rank at every such integer.

First build a kernel vector with polynomial entries eventually positive. Scale the tail columns by $M^\ell$ as in (3) and leave every other column unscaled. All latter columns tend to zero. The limiting matrix is rational, has full rank and admits a strictly positive rational kernel vector by Section 3 and density in a rational nullspace. Keep its nonpivot entries fixed and solve on an invertible limiting minor at variable $M$. This gives rational functions tending to the chosen positive entries. Undo column scaling by multiplying the vector entries at the scaled columns by $M^\ell$. Clear denominators with a common square and positive integer multiplier. We have $G w_\infty=0$ identically with $w_\infty\in\mathbb Z[M]^k$ positive entrywise for all large $M$, where $k$ is the number of types.

Choose an integer $b_0\ge3$ beyond which $w_\infty$ is strictly positive, including $b_0$. For each $b\in E=\{2,\ldots,b_0-1\}$ repeat the pivot argument on the unscaled matrix **at $b$**, starting with a strictly positive rational kernel vector there. Use denominators nonzero at $b$. This gives $G w_b=0$ identically with integral polynomial entries and $w_b(b)>0$ entrywise.

Put $L=\prod_{b\in E}(M-b)^2$ and $L_b=L/(M-b)^2$. Then
$$
 W=A M^h L w_\infty+\sum_{b\in E} L_b w_b
$$
is an integral polynomial kernel vector strictly positive at **all** integers $m\ge2$ for suitable positive integers $h,A$. On $E$ just one positive summand remains. Choose $h$ so the first summand dominates in degree in each entry. With $A=1$ this gives eventual positivity, and increasing $A$ handles the remaining finitely many integers at least $b_0$.

## 6. The inhomogeneous term

For the monic minimal polynomial $f$ of $\alpha$ write
$$
 M^d f((Y+2)/M)=Y^d+c_1(M)Y^{d-1}+\cdots+c_d(M).
$$
All $c_j$ are integral polynomials. At $Y=M\alpha-2$ division by $Y^d$ expresses 1 as an integral polynomial combination of $Y^{-1},\ldots,Y^{-d}$. Division by $Y^{d-1}$ then expresses $R-M\alpha=R-2-Y$ the same way. The short bundles have columns $(1+Y^{-1})^a-1$, $1\le a\le d$, a unit triangular change of basis in these formal powers. Hence $G S=R-M\alpha$ in field coordinates for a signed integral polynomial vector $S$. Finally take
$$
                     N=S+A' M^{h'} W .
$$
Again choose $h'$ large for dominance in degree, then an integer $A'>0$ large enough for the finite initial segment. These polynomials are strictly positive on all integers $m\ge2$, and (2) proves the assertion.

This is an existence proof with a terminating search if desired. Enumerate finite templates with integer polynomials by total description length. Exclude denominator collisions by testing the finitely many possible integers at nonreal places as in Section 2, check the field identity after clearing denominators, and check positivity at integers through a polynomial root bound and the leading signs. The proof guarantees a successful template. No size optimization or uniform degree bound over different inputs is claimed.

## 7. An explicit family

For example $\alpha=1+i$ is a root for the cycle $C_5$ by $P_{C_5}(q)=(q-1)^5-(q-1)$. Put $q=m(1+i)$, $x=m-2$, $z=1-q$ and $D_L=(z^L-1)/q=-\sum_{j=0}^{L-1}z^j$. Use no distinguished vertices and just one path per marker. For each **edge** length $L=2,3,4$ take $h_L |D_L|^2$ markers, where
$$
 h_2=2x^2+6x+5,\qquad h_3=2x+2,\qquad h_4=1 .
$$
These are positive integral polynomial counts for $m\ge2$. In coordinates $(\Re D_L,\Im D_L/m)$ the three rows are respectively
$$
 (x,1),\quad (3x+3,-2x-1),\quad
 (-2x^3-12x^2-18x-8,2x^2-2).
$$
Their weighted sum is $(-m,1)$, giving $\sum h_L D_L=-\overline q$. As (1) gives the deviation $1/D_L$, the correction in (2) is $-q$ exactly. For $m=2$ the marker counts are $20,26,80$. This example is a subdivision of a complete graph for every $m\ge2$.
