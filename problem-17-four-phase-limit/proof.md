# An optimal density for uniform collapse to a Kuramoto square

Denis Titov · Independent researcher

## Statement

Let $G_n$ be simple undirected graphs of increasing order $n$. At each vertex take a phase solving $\sum_{v\sim u}\sin(\theta_v-\theta_u)=0$. Suppose the solution is nonsynchronous and its cosine Laplacian is positive definite modulo the constants. Suppose also that, after a common rotation, **every** phase lies within $\epsilon_n\to0$ of one of $0,\pi/2,\pi,3\pi/2$. No limit proportions, permutation symmetry, equitable partition or bound on the number of distinct phases are required.

**Theorem.** Then
$$
 \limsup_n\frac{\delta(G_n)}{n-1}\le D=\frac{1+2p}{3+p}
 =0.692907706369586\ldots,\qquad p=(1+q)/2,
$$
where $q$ is the unique positive root of
$$
 9q^8+72q^7+288q^6+448q^5+470q^4+88q^3-208q^2-128q-15=0.
$$
Along a subsequence attaining equality the corner proportions, up to dihedral symmetry, necessarily tend to $(p,1,1,1)/(3+p)$.

The value is sharp in this asymptotic class by [O'Keeffe, v1](https://arxiv.org/pdf/2610.21271v1), Theorem 1, the small-splitting construction and its rational realization (in particular Lemmas 2–4). Take successive splittings and rationalization errors tending to zero and sufficiently large graph realizations. That work supplied the constant, lower construction and the idea of testing the soft rotations. Section IV C describes optimality evidence as numerical. The contribution here is the converse for actual graph sequences. The proof concerns uniform distance to the four corners. An exceptional set of distant vertices is not allowed, even at vanishing density. This neither supplies a new finite witness at order at most 4000 nor bounds the unrestricted critical connectivity by $D$.

## 1. Reduction without regularity assumptions

Use mass $1/n$ at a vertex and $1/n^2$ on an unordered edge. Write $\int_i$ for integration on group $i$ (indices modulo four), and $\int_{ij}$ for edges joining adjacent groups, always counted once. Pass to a subsequence realizing the limsup $d$, assume $d\ge D$, and take limits of the four masses $m_i$ and six cross edge masses. In asymptotic expressions we also use $m_i$ for current masses before the limit. The phase at a vertex of $i$ is $i\pi/2+s_u$ modulo $2\pi$.

At each vertex the two neighboring-group degrees divided by $n$ differ by $o(1)$ by equilibrium. The four adjacent edge masses thus have a common limit $H$. Opposite edge masses tend to zero by stability on vectors constant on each group (test each group indicator and sum). If $H=0$, every positive limiting group has mass at least $d$, so just one has positive mass. In that case every vertex sees a complex neighbor sum, divided by $n$, of magnitude bounded away from zero and pointing uniformly near that one corner. Equilibrium and a positive Hessian diagonal force alignment with this sum. Phases in an open semicircle must agree, by applying equilibrium at a maximal phase and using connectivity. This contradiction proves $H>0$, hence all masses are positive.

Let $t_i$ be the average of the two normalized neighboring degrees at each vertex of $i$. Rotate to impose $\int_0 t_0 s=0$ and put $h^2=\sum_i\int_i s^2$, $\eta=\max|s|=o(1)$. This additional rotation is $o(1)$. If $h=0$, stability on group rotations fails since adjacent edges have zero cosine, and opposite ones nonpositive. Thus $h>0$. All estimates below hold even for $\eta/h$ unbounded.

Define $K_i=\int_{i,i+1}\cos(\theta_v-\theta_u)$ and let $B$ be the total opposite edge mass. Write $S$ for the sum of $(s_u-s_v)^2/n^2$ over all internal edges. Multiplying equilibrium by $s_u$ and summing gives
$$
 \sum_i K_i=S-\int_{\rm opp}(s_u-s_v)^2+O(\eta h^2).
 \tag{1}
$$
Indeed on a forward adjacent edge the product is $(s_u-s_v)\cos(s_u-s_v)$, which differs from $\sin(s_u-s_v)$ by a cubic error. On internal and opposite edges the leading signs are respectively negative and positive. The sum of all squared differences with edge mass is at most $h^2$ by completion to the complete graph.

On group constants the Hessian is a positive semidefinite four-by-four Laplacian. Its trace is twice the sum of the six cosine masses. By (1), $\sum_i K_i\le O(h^2)$, so $B=O(h^2)$ and this trace is $O(h^2)$. Each entry is consequently $O(h^2)$, in particular each $K_i$ is. For clarity, let $a_+,a_-$ be the two normalized adjacent degrees at a vertex. Equilibrium and $|1-\cos t|\le t^2/2$ give
$$
 |a_+-a_-|\le n^{-1}\!\!\sum_{v\sim u,\ \rm internal\ or\ opposite}\!|s_u-s_v|
 + (2n)^{-1}\!\!\sum_{v\sim u,\ \rm adjacent}\!(s_u-s_v)^2 .
$$
The first term has $L^2$ norm $O(h)$ by Cauchy–Schwarz at each vertex and summing. The second has norm $O(\eta h)$ by the same estimate. Thus either adjacent degree may be replaced by $t_i$ in integrals against $s$ at cost $O(h^2)$, and against $s^2$ or $\phi_i^2$ (defined below) at cost $O(\eta h^2)$. Since $K_i=\int_{i,i+1}(s_u-s_v)+O(\eta h^2)$, successive weighted means differ in their numerators by $O(h^2)$. Hence $\int_i t_i s=O(h^2)$ for every group.

Write $\mu_i=m_i^{-1}\int_i s$, $\phi_i=s-\mu_i$, $R_i=\int_i\phi_i^2$, and $X_i=\sqrt{m_i R_i}$. Since $\int_i t_i\to H>0$, we have $|\mu_i|\le C(\sqrt{R_i}+h^2)$ and $\sum X_i^2\ge c h^2$ for some fixed $c>0$ eventually. Also $S\le\sum X_i^2$ by completion inside each group.

## 2. Neighbor covariances

Set $l_i=(D-m_i)/2$. Up to an error with integral $o(1)$, $t_i\ge l_i$. More precisely its deficit is at most $o(1)$ uniformly plus half the opposite degree. Its product with $s^2$ or $\phi_i^2$ has deficit integral $o(h^2)$ since $B=O(h^2)$ and $\eta=o(1)$. In particular in the limit
$$
 m_i l_i\le H\le m_i m_j \quad(j=i\pm1).
 \tag{2}
$$
Put $M_i=\int_i t_i s^2$. For adjacent groups write $C_{ij}=\int_{ij}s_us_v$. We claim
$$
 M_i\ge l_i R_i-o(h^2),\qquad
 C_{ij}\le\sqrt{(m_j-l_i)(m_i-l_j)R_iR_j}+o(h^2).
 \tag{3}
$$
For this and subsequent asymptotic bounds one may use limiting constants in front of second-order quantities. To see the second claim put $V_i=\int_i t_i\phi_i^2$. Expansion and the weighted means give $V_i=M_i+H\mu_i^2+o(h^2)$. Similarly
$C_{ij}=\int_{ij}\phi_i(u)\phi_j(v)-H\mu_i\mu_j+o(h^2)$.
The integral over all pairs of the two centered functions vanishes, so use Cauchy–Schwarz on the missing pairs. The two squared norms are $m_jR_i-V_i+o(h^2)$ and $m_iR_j-V_j+o(h^2)$. Add $H|\mu_i\mu_j|$ and use two-dimensional Cauchy–Schwarz again. The resulting squared factors are $m_jR_i-M_i+o(h^2)$ and its counterpart, proving (3). In particular if $d>D$, one can improve the first inequality by $(d-D)R_i/2$ to leading order while keeping the second unchanged.

## 3. A family of two tests

Choose either pattern of forward group increments
$$
 d^{(0)}=(1,-1,-1,1),\qquad d^{(1)}=(1,1,-1,-1).
$$
Here edge $i$ is from $i$ to $i+1$. Each pattern sums to zero and hence integrates to group constants $r_i$. Test stability on $r_i+b_i\phi_i$ where $b_i$ may depend on the pattern. The internal cost is at most $\sum b_i^2X_i^2$, and opposite edges have nonpositive contribution. On adjacent edges the constant part is $\sum K_i\le\sum X_i^2+o(h^2)$. The quadratic correction in $\phi$ is $O(\eta h^2)$. The cross term is
$$
 -2\sum_i b_i\{d_{i-1}(M_i-C_{i,i-1})+d_i(M_i-C_{i,i+1})\}+o(h^2).
$$
For example, replacing $\phi_i$ by $s_i$ in that cross term costs $O(|\mu_i|\sum_j|K_j|)=o(h^2)$. The sign comes from multiplying the forward increment by $(s_u-s_v)(b_j\phi_j-b_i\phi_i)$.

Mix the two tests with probabilities $e$ and $1-e$, $0<e<1$. The two increments at $i$ agree with probability $e_i=e$ for even $i$ and $1-e$ for odd $i$. For any positive numbers $y_i,t_i'$ choose $b_i$ so that the expectations of $b_i d_{i-1}$ and $b_i d_i$ are respectively $y_i,t_i'$. Explicitly $b_i d_{i-1}$ is $(y_i+t_i')/(2e_i)$ when the increments agree and $(y_i-t_i')/(2(1-e_i))$ otherwise. Its second moment is
$$
 L_i=\frac{(y_i+t_i')^2}{4e_i}+\frac{(y_i-t_i')^2}{4(1-e_i)}.
$$
Take a limit $x_i=\lim X_i/h$ on a further subsequence. The nonnegative vector $x$ is nonzero. From (3) and nonnegativity of the averaged test,
$$
 \sum_i (G_i/m_i)x_i^2 \le
 2\sum_{i\to j}(t_i'+y_j)\sqrt{\frac{P_{ij}}{4m_i m_j}}x_ix_j,
 \tag{4}
$$
where only the four forward adjacencies are counted and
$$
 G_i=(D-m_i)(y_i+t_i')-m_i(1+L_i),\qquad
 P_{ij}=(2m_i+m_j-D)(m_i+2m_j-D).
$$
If $d>D$, (4) is strict by the strengthened first bound in (3).

When all $G_i>0$, rescale $x_i$ by $\sqrt{G_i/m_i}$. The off-diagonal block between even and odd coordinates has squared Frobenius norm
$$
 \mathcal F=\sum_{i\to j}\frac{(t_i'+y_j)^2 P_{ij}}{4G_iG_j}.
$$
Thus (4) requires $\mathcal F\ge1$, strictly so for $d>D$, by Cauchy–Schwarz and $2ab\le a^2+b^2$. The following certificate proves the reverse inequality, with equality possible at only one mass vector.


## 4. Four-mass lemma and exact certificate

Rotate and reflect the groups so the masses are $(w,a,b,c)$ with $w\le b$, $w\le c\le a$. By (2), $2w+c\ge D$. Together with unit sum these four linear inequalities define a tetrahedron with vertices
$$
 O=(1,1,1,1)/4,\quad U=(D-1/2,1-D,D-1/2,1-D),
$$
$$
 V=(D/3,1-D,D/3,D/3),\qquad W=(D/3,D/3,1-D,D/3).
$$
This follows by setting each triple of the four inequalities to equality. The true region also satisfies $H_a,H_b\ge0$ where $H_s=2wc-s(D-s)$ by (2). The point $E=(p,1,1,1)/(3+p)$ is interior to edge $UW$. Split along $EOV$.

**Four-mass lemma.** At every feasible point there are positive test coefficients as above with $G_i>0$ and $\mathcal F\le1$, strictly below one away from $E$.

The certificate consists of [tree.json](tree.json) and the independent arithmetic verifier [certificate.py](certificate.py). Run `python3 -I certificate.py` in this directory with assertions enabled. Every list node $[i,j,L,R]$ splits the simplex along its edge $ij$ by midpoint bisection. The left child replaces vertex $j$ and the right replaces $i$. The roots are ordered $EOVU,EOVW$. In each leaf use barycentric coordinates, homogenizing constants by their sum $\sigma$. Test $-1$ or $-2$ checks strict negativity of every coefficient of $H_a\sigma^2$ or $H_b\sigma^2$ respectively. These leaves are impossible. Test codes $2,3,\ldots$ give successive exact decimal rows $(e,y_0,\ldots,y_3,t'_0,\ldots,t'_3)$ in the data. Tests 0 and 1 use the algebraic row below.

The verifier checks positivity of each linear $G_i$ at the four vertices and expands
$$
 F=G_0G_1G_2G_3-\tfrac14\sum_{i\to j}(t_i'+y_j)^2 P_{ij}G_{i+2}G_{i+3}.
$$
In test 1 subtract also $(31/2000)H_b\sigma^2$, which only strengthens the requirement. Every coefficient of the resulting homogeneous quartic is strictly positive except the pure fourth power at $E$ for the algebraic tests. This exception is zero as shown below. Since coordinates are nonnegative, this proves the lemma. The computation uses rational bisection and integer intervals rounded outwards at scale $10^{32}$. The eight appearances of the exceptional coefficient are handled analytically. There are 535 excluded leaves and 440 positive tests, with 15,392 strict coefficient checks.

### Identity at the sharp point

Let $k=1-p$, $r>0$ satisfy
$$
 r^2=1+q/p^2,\qquad
 4(1-q^2)r=2q^2r^2+(3q-1)(q+1).
$$
After substituting the first expression for $r^2$, the squared second equation follows from the defining polynomial of $q$ (multiply the difference, right squared minus left squared, by $(1+q)^4$). Both sides are positive since $0.65<q<0.66$. Use
$$
 e=\frac{1+4pk/r-2k^2}{4p^2},\quad
 T=e(1+p)/p,\quad A=2(1-e)p-(1-2e)kr,\quad
 B=2(1-e)p-kr,\quad C=2e(p-k/r).
$$
The row is $(e,T,A,C,B,T,B,C,A)$. To check $\mathcal F=1$ algebraically, evaluate the quadratic form left minus right of (4) on $(0,1,s,1)$. Only edges 1 and 2 have nonzero off-diagonal coefficient at $E$. For this fixed row the resulting polynomial is
$$
 2[2p(A+B)-1-L_1]+(4pC-1-L_2)s^2-4k(B+C)s.
$$
At $s=r$ its value and derivative coincide with those of
$$
 e[2k^2s^2+(2ps-2k)^2]+(1-e)2(2p-ks)^2-(2+s^2)
$$
by substitution of $A,B,C$. Both bracketed costs at $r$ equal $2+r^2$: expand, use the second equation to eliminate $r$ and the first to eliminate $r^2$. The derivative is $2[(2k^2+4ep^2-1)r-4pk]=0$. A double root therefore gives
$[2p(A+B)-1-L_1][4pC-1-L_2]=2k^2(B+C)^2$.
This is exactly $\mathcal F=1$. Also $H_b(E)=0$, so the exception is justified in either test. This completes the proof.

## Scope of the conclusion

The certificate also yields a rigidity statement about the limiting wiring at equality. Each of the three large groups has the minimum possible average adjacent degree $p/(3+p)$ on each side, because its edge mass is bounded above by the small-to-large edge capacity and below by (2). Both links to the small group become complete in density. Each large group is internally complete up to $o(n^2)$ missing edges, and its two normalized adjacent degrees tend in mean absolute deviation to $p/(3+p)$. This follows from the degree deficits in Section 2 and equality of their averages. These conclusions impose no finite-size rate and no uniqueness of the fine wiring. The certificate verifies a converse theorem, not a solution file for the graph checker.

