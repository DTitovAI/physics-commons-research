# A rank bound from time ordering on neighbouring bonds

## 1. Setting and bounds

Take a finite open spin chain. Sites have dimension at most $d\ge2$, the range (diameter in bonds) is at most the positive integer $R$ and the essential supremum of the sum of incident term norms at each site is at most one. Time can be rescaled by the original bound. Terms are Hermitian and can be bounded measurable functions of time. The input is a pure product. Schmidt coefficients are amplitudes, in decreasing order starting at 1 and extended by zeros. Write $D=d^R$. Constants may depend on $d,R$. All logs are natural unless otherwise indicated.

Group $R$ sites at a time, starting outwards from the cut. One can pad either side by inactive sites. Assign each term to one bond between adjacent groups, including one-group terms on an incident bond. Each bond Hamiltonian has norm at most a constant $J$. We will prove the following estimates.

* For any $t$ and integer $m\ge A(1+t)$, the evolution has an operator-norm approximation within $e^{-c m^2}$ of operator Schmidt rank at most $e^{C m}$.
* For $0<t\le 1$, for the output on a product state, with $r\ge1$ integral,
$$
 s_{3D^{r-1}+1}\ \le\ C e^{-c r^2}(C t)^{2r-1}.
 \tag{1}
$$
* If the generator is static, then for $t$ small and any integer $q\ge1$ there is an approximation to the output with error at most $C(Ct)^q$ and Schmidt rank at most $\exp(C\sqrt{q\log(e+q)})$.

The first estimate concerns the full operator. The last two may be obtained after removing separate left and right evolutions, which does not affect the physical Schmidt coefficients. We use approximation in vector norm for these two. No uniformity in derivatives or switching count is required.

## 2. Dyson series with local records

Expand only a buffer of $b$ consecutive bonds containing the cut. The complementary evolution on the two exterior pieces is factored out on the left, using the interaction picture. Only the two end bonds of the buffer have their factors dressed by exterior evolution. The buffer will have at least four bonds. Expand each undressed bond in a fixed product matrix basis on its two groups, absorbing $-i$ into scalar coefficients. The sum of absolute coefficients is bounded by a constant $a$ at almost every time. Conjugate the end factors as needed. The norm of each matrix factor is at most one at real times.

Dyson histories are ordered **on each bond separately**, with a letter (basis term) and time at each event. Integrate the ordered times separately for the bonds. This counts the full series once since global order partitions those simplices up to null sets. At each group multiply the incident factors in time order, latest on the left. The only information from two distinct bonds needed to do this is the relative order of events on neighbouring bonds. At each exterior use the whole dressed factor on that side. Absolute convergence follows from the exponential series.

Partition the time interval into $M=\max(1,\lceil t\rceil)$ equal intervals of length at most one. On each such interval use half-open dyadic subintervals. For an event on bond $i$ choose the **shallowest** dyadic cell that contains the event and no other event of bonds $i-1,i,i+1$ within the buffer. Start at depth zero in its time interval. Ignore ties and dyadic endpoints, which have zero measure. Give the bond cost
$$
 c_i=\sum_{\text{events on }i}(1+\text{depth}).
$$

Here is a precise local factorization of this partition of integration space.

1. A record on one bond stores its letters and cells in increasing order. Cells on that bond must be disjoint. Require disjointness also between cells on consecutive bonds, testing only those pairs. For actual times this is automatic by nesting of dyadic intervals and isolation of each event.
2. For each event of positive depth, its parent must contain some other event on the three bonds. By dyadic nesting and the disjointness tests, any other incident cell meeting that parent lies inside it. Thus this test uses just cells. To keep the tests between adjacent records, store two bits at each such event saying whether its parent has a witness on the left and on the right. Require **exact** equivalence of each bit with the corresponding neighbour test, using zero for a missing neighbour. Witnesses on the bond itself are read locally. Require at least one witness in total.
3. These are necessary and sufficient. Every independent choice of times inside the indicated cells produces those same records and passes the same tests. A valid set of records has no multiplicity from witness choices. Relative orders at every group are fixed. Integration over the cells therefore uses only single-bond data and adjacent-bond tests and products. In particular the end factors, which may still depend on continuous times, integrate on their own exterior side.

The number of possible records at one bond with $c_i\le m$ is at most $\exp(C(m+M))$. Indeed the base intervals form a nondecreasing sequence of at most $m$ entries with at most $2^{m+M}$ possibilities for each length. The depths form a weak composition of total at most $m$. Their binary addresses use at most $m$ bits in total. The letters and flags cost a bounded number of bits per event.

Keep the histories with at least one affordable **interior** bond ($c_i\le m$, excluding both end bonds). Assign a history to the first such bond from the left. Given that bond and its record, the earlier-cost restrictions are entirely on the left. The compatibility tests, time integrals and products split into two independent sides, with the factors on the selected bond specified by its record. Put the scalar integral from that bond on either side. Consequently the sum for that record is one tensor product across the selected bond. This uses the first affordable bond, not a constraint on the sum of all costs. Absolute convergence justifies the separation. Moving the cut back to the required bond costs at most $D^{2b}$ in rank. The result has operator Schmidt rank at most
$$
 b D^{2b}\exp(C(m+M)).
 \tag{2}
$$

## 3. A tail estimate that pays for the time addresses

After summing absolute coefficient bounds, the measure on times is bounded by the product of independent rate-$a$ Poisson processes times $e^{abt}$. In each base interval and for an interior bond, consider the superposition of its triple of bonds. Rescale that interval to $[0,1]$. Its intensity is at most $3a$. For $k\ge2$ points in order, let $g_1,\ldots,g_{k-1}$ be the successive gaps. Each depth in this triple when isolating against just the triple is at most $1+\log_2(1/\text{nearest gap})$. This bounds the required depths on the middle bond. Each gap is used at most twice. For $0<\eta<1/2$ the exponential of $\eta\log 2$ times the middle cost in this interval is thus at most
$$
 2^{2\eta k}\prod_{j=1}^{k-1}g_j^{-2\eta}.
$$
This bound works also at $k=1$. For $k\ge1$ the integral of the product over the ordered unit simplex equals
$$
 \frac{\Gamma(1-2\eta)^{k-1}}{\Gamma(k+1-2\eta(k-1))}.
$$
This is the Dirichlet integral including the two exterior gaps with exponent zero. The ordered Poisson density is at most $(3a)^k$. The sum converges, so the moment is bounded independently of interval length. Within a residue class of middle bonds modulo three the triples are disjoint. Hölder's inequality over the three classes, with independence across base intervals, yields
$$
 \mathbb E\exp(\lambda\sum_{i=2}^{b-1} c_i)\le e^{C bM},
 \qquad \lambda=\eta\log(2)/3 .
$$
The discarded operator norm is at most
$$
 \exp(C b M-\lambda(b-2)m).
 \tag{3}
$$
Take $b=m$, increasing the threshold $A$ in part 1 as necessary. Equations (2) and (3) prove the first assertion. In particular for $t\ge1$, sum the $2\alpha$ powers of the Schmidt coefficients in successive rank bands. Through $m_0=\lceil C_0(t+1/\alpha)\rceil$ the sum is at most $\exp(C m_0)$. Subsequent bands contribute at most $\sum_{m\ge m_0}\exp(C(m+1)-2c\alpha m^2)$, bounded for large enough $C_0$. This proves the joint upper bound $O(t+1/\alpha)$ for both classes.

## 4. Simultaneous depth and small-time decay

We supply details because multiplying two separate tail bounds would be unjustified. Fix a control profile on the unit interval by rescaling actual time. Multiply its generator by a complex scalar $z$. At $z=t$ this is the desired evolution. Use inverses, not adjoints, for complex interaction pictures.

For a product matrix seed of norm one on a single group, conjugation $U^{-1} B U$ by any subchain evolution from 0 to any time in $[0,1]$ has norm at most two on a disk $|z|\le\rho$ of fixed positive radius. Indeed the nested commutator expansion at order $k$ uses at most $\prod_{j=0}^{k-1}(j+2)$ choices of successive bonds touching the current interval. The commutators cost $(2J)^k$ and the time simplex contributes at most $1/k!$. The same proof applies to seeds on two sites with $j+3$ instead. These convergent bounds follow by iterating the conjugation integral equation with the seed at the latest step, without differentiating the control. Shrink $\rho<1$ as necessary.

Let $F(z)$ be the full evolution in the interaction picture of all bonds except the physical cut. The dressed cut expansion just bounded gives $\sup_{|z|\le\rho}\|F(z)\|\le C$. Its Taylor coefficient of order $k>0$ is a sum of terms containing cut insertions and nested commutators from the two sides. The union of sites touched is in an interval reaching $a$ groups on the left and $b'$ on the right with $a+b'\le k+1$. Indeed the first insertion uses two groups, later cut insertions use those same two, and each commutator enlarges the interval by at most one. For $k<2r-1$ one of the two reaches is at most $r-1$. Applied to the input, the entire Taylor sum below that degree has rank at most $2D^{r-1}$. Split the terms by which side is short, keeping the original product outside those groups on that side. Assign the identity to either class.

Now use the buffer picture of part 2 on the unit interval. Denote its evolution by $V(z)$ and the corresponding one with the physical cut deleted by $V_0(z)$. Then $F(z)=V_0(z)^{-1}V(z)$. The same exterior evolution was removed in both. Both $V_0(z)$ and its inverse factor across the physical cut and have norm at most $e^{C b}$ by the bound on exterior dressing of the end seeds. In (2)–(3) the rate can be taken constant on the whole disk, including that dressing. The partition of histories is independent of $z$. Take $b=m$. Multiplying the retained sum by $V_0(z)^{-1}$ gives an analytic $G_m(z)$ of rank at most $e^{C m}$ with
$$
 \sup_{|z|\le\rho}\|F(z)-G_m(z)\|\le C e^{-c m^2}.
$$
Analyticity follows from absolute locally uniform convergence, also separately for each side of each selected record. In particular $G_m$ is a sum of at most $e^{C m}$ **analytic product terms** across the physical cut. To move a cut, simply take matrix entries on the intervening groups.

For sufficiently large $r$ choose $m=\lfloor\epsilon r\rfloor$, with fixed small $\epsilon>0$. Approximate $F(t)$ by its own Taylor series below $2r-1$ plus the coefficients of $G_m$ from $2r-1$ through $r^2$, evaluated at $t$. The additional rank is at most $(r^2+1)^2e^{C m}$ by the product rule and thus at most $D^{r-1}$ for large $r$. Cauchy estimates and $0<t\le\rho/2$ give error at most
$$
 C (t/\rho)^{2r-1} \big(e^{-c m^2} + 2^{-(r^2-2r+2)}\big).
$$
This proves (1) for large $r$ and small $t$. For the finitely many small $r$ simply keep the low Taylor degrees alone. For $\rho/2\le t\le1$ the first part with $m=\lfloor\epsilon r\rfloor$ gives the same bound after enlarging constants.

## 5. Static Taylor rank

Take the coefficient of degree $k$ of the same $F(z)$ for a static generator. The support argument allows the chain to be truncated to $q+1$ groups each way for all $k<q$. Each coefficient is a sum of at most $k+1$ products of powers from $\exp(izH_0)\exp(-izH)$, where $H_0$ has the cut removed. The first factor at each degree has rank at most $q+1$ by the binomial formula across the cut.

For $H^j$ on the truncated chain and $1\le j\le q$, choose $b=\lceil\sqrt{q\log(e+q)}\rceil$ consecutive bonds near the cut. In each word of $j$ bond terms some such bond occurs at most $q/b$ times. Select the first such bond. Record the positions and product letters at this bond. Sum over the interleavings at all other positions as follows. In each run between selected letters (also before and after), record just the number of terms from the left. Left and right terms commute, giving the product of binomial multiplicities for these shuffles. Restrictions on earlier bonds belong wholly to the left words. For each such record we obtain one product across the selected bond. Choices of the bond, positions, letters and run counts cost $\exp(O((1+q/b)\log(e+q)))$. Transferring back to the physical cut costs at most $D^{2b}$. Including all degrees gives the claimed rank. The Taylor error follows on $t\le\rho/2$ by the uniform bound on $F$. The reduction to powers here uses time independence.
