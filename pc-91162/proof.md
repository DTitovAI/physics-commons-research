# Convex delay and uniform finite-facet estimates for a segmented reflector

**Revised scope.** The original question concerns $\lambda>0$. The endpoint used in the quantitative extension is corrected in §10. The point value previously imported from the proposal and its lower bound are withdrawn. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10727#issuecomment-8137293910).

## 1. Answer to PC-91162

Set $T=\log 2$. For every $\lambda>0$ the limit exists. The following function determines it by finite operations to any prescribed absolute error. For integers $k\ge100$ set $q=1/k$. Let $P_k(\lambda)$ be the rational linear program value in §3, with mesh $h$ specified there. Then
$$
 P_k(\lambda)-30h\ \le\ F(\lambda)\ \le\ P_k(\lambda)+100q .
 \tag{1}
$$
In particular $F(\lambda)=\sup_{k\ge100}(P_k(\lambda)-30h)=
\inf_{k\ge100}(P_k(\lambda)+100/k)$. One may intersect the enclosures. No input about the finite-$N$ optima is needed. For a real parameter one needs access only to rational approximations. The size of these programs can be enormous.

We use the launch, graph and seam conventions of the [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91162), including the prohibition on touching an endpoint after reflection. The coordinates and the ordering observation below come from Zhang and Cui, [A narrow receiver and the cost of mirror blocking](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md), §§4–5, accompanying [proposal 10408](https://github.com/OpenRSI-Foundation/physics-commons/issues/10408). Their estimates for the transition leave convergence at a fixed positive parameter open. Here we cut the *viewing coordinate* into cells. Within one cell the limiting ray transport is affine in its initial coordinate and its target offset. This permits both a finite relaxation and recovery with strict clearance. A separate rearrangement on a low strip fills the aperture exactly.

**Scope and comparison.** Qingyun Qian's [submission 10724](https://github.com/OpenRSI-Foundation/physics-commons/issues/10724) and [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/b012c94bc280fdfd29bbd4004260cc477346e12a/problems/PC-091162-solution/proof.md) already give a solution by finite programs, with convergence, continuity and monotonicity. We found that submission after drafting §§1–7 and before posting. The existence result and the idea of blending patterns in viewing coordinates overlap. Our patterns use polytope vertices with two endpoint controls, and we complete the layout by selecting a cut and sorting the low pieces.

**Additional conclusions.** Section 8 gives an explicit facet threshold at which (1) holds also for the finite optimum, hence a uniform error of order $N^{-1/5}$ on each bounded scaled-width interval. Section 9 proves convexity of $F$ by putting the parameter into a count constraint. Define $F(0)=\lim_N J_N(0)$. The corrected §10 uses viewing ranges on each time prefix to prove $F(0)=\int_0^{\log 2}d(t)^2\,d[e^{-S(t)}(e^t-1)]\simeq0.19241309$ and $e^{-\lambda/2}F(0)\le F(\lambda)\le F(0)$. Hence the profile extends continuously to zero and is globally Lipschitz with constant $F(0)/2$. Strict decrease and the uniform $O(N^{-1/8})$ estimate on $0\le b\le1/4$ use the separate positive-width estimates from the end of §7 and §§8–13 of Zhang and Cui.

The rates are upper bounds on errors. Optimality of the powers is open.

## 2. Optical identities

Write $d=2-x=2e^{-t}$, $w=1/d$, $S(t)=\operatorname{arsinh}(6/d)$ and
$$
 s=\operatorname{arsinh}((6-f)/d),\quad
 r=\operatorname{arsinh}\big(\sinh s/(1+uw(t))\big),\qquad U=Nu.
$$
Here $0\le t\le T$, $0<s<S(t)$, $0\le U\le\lambda$. We consider sufficiently large $N$ throughout. The slope of the graph is $e^r$ by the given reflection law, so
$$
 \frac{ds}{dt}=\frac{\sinh s-e^r}{\cosh s},\qquad
 -1\le s'\le -1+2\lambda/N . \tag{2}
$$
Indeed $0\le s-r\le \log(1+uw(t))$. The target offset on the interior extends continuously to the two endpoints by the slope law, since the slope is bounded away from 1 for a fixed closed facet with $f<6$. Conversely a smooth prescribed $U(t)$ in this range and a solution of (2) staying in the strip give a smooth graph $f=6-d\sinh s$ with precisely that outgoing direction. The excess integrand against $dt$ follows from $dx=d\,dt$ and $\cosh r-\sinh r=e^{-r}$. It is $d(d+u)e^{-r}=C(t,s)+O_\lambda(1/N)$ with $C(t,s)=d^2e^{-s}$. It is nonnegative. The derivatives of $C$ in $t,s$ have absolute values at most 8 and 4 respectively on the nonnegative quadrant.

At $v\ge t$ up to $T$, the ray coordinate is
$$
 \sigma(v)=\operatorname{arsinh}\left(\sinh s\,
                  \frac{1+uw(v)}{1+uw(t)}\right),\qquad
 N(\sigma(v)-s)= U\tanh s\, (w(v)-w(t))+O_\lambda(1/N). \tag{3}
$$
This follows by straight-line interpolation and Taylor expansion on a compact set. The drift is nonnegative and at most $\lambda/N$ by the log ratio bound. This prevents contact farther along the same facet. On the open product of two ordered facet intervals the difference of the earlier ray coordinate and later graph coordinate never vanishes. Hence it has one sign, with the corresponding weak inequalities on the closed product. This also applies to two ordered pieces cut from one facet. In recovery we enforce strict inequalities even at the far endpoints of the later graph.

## 3. Specification of the finite programs

Choose an integer $\Lambda\ge1+\lambda$, an integer $L\ge100\Lambda/q$ and $h=1/M\le q^2/(1000\Lambda)$ with $M$ a positive even integer. Set $\gamma=50\Lambda h$. Use a multiple $T^+$ of $h$ in $[T,T+2h]$. Use bins of width $h$ starting at $t_a=ah$ up to $T^+$ and at $s_j=jh$ up to 3, starting both indices at zero. Each bin includes its left end. The very last end may be included. Use rational data
* $\widehat\lambda\in[\lambda,\lambda+h]$ and $S_a\in[S(t_a),S(t_a)+h]$,
* $w_a,b_j,C_{aj}$ within $h$ of $w(t_a),\tanh s_j,C(t_a,s_j)$, with $0\le b_j\le1$ and $0\le C_{aj}\le4$.

All choices satisfying these tolerances work. For example take upper endpoints of sufficiently short interval enclosures, rounding up to the grid only for $T^+$, and clip to the specified ranges. Exponentials, logs and square roots need only their usual convergent series with remainder bounds or rational bisection.

A cell in bin $j$ has length $L$ in scaled coordinates. In (4) the label $b_j$ approximates a hyperbolic tangent and is distinct from the physical receiver width $b=\lambda/N$. A cell pattern consists of an ordered list of $m\ge1$ pieces with nondecreasing time indices $a_i$ satisfying $s_j\le S_{a_i}+3h$. Ties retain the list order. Piece $i$ carries endpoints and two controls
$$
 0\le l_i<r_i\le L,\qquad D_i=r_i-l_i\ge q,
 \qquad 0\le U_i^-,U_i^+\le\widehat\lambda .
$$
For every $i<p$ choose one of the following two inequalities. Apply the same choice to **both** $(y,U)=(l_i,U_i^-),(r_i,U_i^+)$.
$$
 y+U b_j(w_{a_p}-w_{a_i})\ \le\ l_p+\gamma
 \quad\text{or}\quad
 y+U b_j(w_{a_p}-w_{a_i})\ \ge\ r_p-\gamma . \tag{4}
$$
For a single time label the drift in (4) is zero. Cutting $\gamma$ off the right of each interval for that label makes their interiors disjoint. Thus $m\le (T^+/h)\lceil 2L/q\rceil$. Enumerate all lists of labels and side choices up to this bound. Each gives a compact rational polytope, possibly empty. Take its vertices as the patterns used in the program. A convex combination of these vertices represents any point in that polytope for all the linear quantities below.

Assign a nonnegative weight $f_P$ to each vertex pattern $P$, tagged with its bin $j(P)$. This is a cell count divided by $N$. Minimize
$$
 \sum_P f_P\sum_{i\in P} C_{a_i,j(P)}D_i
$$
subject to
$$
 \sum_{P:j(P)=j}L f_P\le h,\quad
 \sum_P m(P) f_P\le1+2q,\quad
 \sum_P f_P\sum_{i:a_i=a}D_i\le h,\quad
 W:=\sum_P f_P\sum_i D_i\ge T^+-4q. \tag{5}
$$
The first and third constraints apply separately to every indicated bin. All index sets are finite. Enumeration of full-rank active systems and rational feasibility checks suffice both here and in generating the vertices. We prove feasibility next.

## 4. Extracting patterns from arbitrary layouts

Fix the program first, then let $N$ increase. For brevity write $P_k$ for the program value. All $o_N(1)$ terms in the proof refer to this fixed mesh and fixed $\lambda$. A feasible optical layout always exists, for instance one facet with $s=1.5-t$ and $u=0$. Take nearly minimizing layouts along a liminf subsequence. On the $s$ axis use a grid of spacing $L/N$ with one common shift, uniform in a period. Cut each facet at the levels of this grid. By (2) the sum of the $s$-lengths over all facets is at most $T$. The expected number of cuts is at most $NT/L$. A shift avoiding all endpoints with at most that many cuts exists by integration (the count is integer-valued).

In each cell retain the pieces with scaled length $D=N|\Delta s|\ge q$. At most $N(1+T/L)$ pieces precede this deletion. Each retained piece takes time between $D/N$ and $D/(N-2\lambda)$, hence at most $2L/N$ eventually. Group pieces by cell in chronological order, assigning time by the start of each piece. Assign the cell to the bin of its left edge, clipping a negative left edge to zero. For each $j$ there are at most $Nh/L+2$ cells so assigned. Measure the endpoints in scaled distance from the actual left edge. Use the two actual endpoint values of $U$.

The starting $s$ lies within $h+L/N$ of $s_j$, and $S$ is 1-Lipschitz. Hence the label passes the eligibility test for large $N$. Use the sign observation of §2 for each pair. Compare both endpoints of the earlier piece with the endpoint giving the required extreme on the later piece. In (3) replacing $\tanh s$ by $b_j$ costs at most $2h+L/N$ in this factor. Each $w$ differs from the label value by at most $3h+4L/N$ since $|w'|\le2$ up to $T^+$. Thus the scaled error is at most $10\Lambda h+o_N(1)<\gamma$. This gives (4), even when time indices coincide.

Count each cell with weight $1/N$, decomposing its data into a convex combination of vertices. The bin space budget holds up to $2L/N$, the number budget holds, and per time bin the total scaled length divided by $N$ is at most $h+2L/N$ by disjointness in time. By (2) the retained mass is at least
$$
 (1-2\lambda/N)T-q(1+T/L).
$$
Pass to a convergent subsequence of the bounded finite vector of weights. The resulting vector satisfies (5), since $T^+\le T+2h$. Thus the program is feasible and compact. On the retained pieces the sampled cost differs from the actual density by at most $13h+o_N(1)$ by §2. Charging $D/N$ instead of duration can only decrease the nonnegative sampled cost. The deleted portions had nonnegative cost too. Consequently
$$
 P_k\le\liminf_N J_N(\lambda/N)+30h. \tag{6}
$$

## 5. Separating a strip for completion

Fix optimal weights. Write $M_j=\sum_{P:j(P)=j} f_P\sum_iD_i$ for the scheduled mass in bin $j$ and use $M[z,z')$ for the sum over left edges in that interval. Note $W\le T^+<0.70$. Among mesh edges $z\in[0,1.5]$ choose $c$ maximizing $z-M[0,z)$. Comparison with $1.5$ and then with every earlier edge gives
$$
 c-M[0,c)\ge 1.5-T^+>0.78,\qquad
 M[z,c)\le c-z\quad(0\le z\le c,\ z\text{ a mesh edge}). \tag{7}
$$
This is the reason we can make room for a completion without assuming an unused strip in the optimum. We retain patterns only for $s_j\ge c$ (high). For $s_j<c$ (low) remember just the mass $M_{aj}$ at each time and space label. In particular $\sum_a M_{aj}=M_j$ for low $j$.

Set $\beta=1-q,\ \theta=1-5q,\ e=q^2$. Real time bins are the program bins compressed by $\alpha=T/T^+$. We have $\alpha\ge1-3h>\theta\beta$. Within each high bin make $\lfloor N\theta f_P\rfloor$ copies for each $P$, placing disjoint cells of width $\beta L/N$ followed by guards of width $2\Lambda/N$ from $\beta s_j$ upwards. They fit below $\beta(s_j+h)$ since $\theta(\beta+2\Lambda/L)<\beta$. Denote a cell's bottom coordinate by $s_0$.

Inside each actual time bin place all its high pieces consecutively, ordered by cell and, in that cell, by list order. Allocate duration $\beta(D_i-2e)/N$ to each copy of piece $i$. These lengths are positive and their sum fits by (5). The unused part in that time bin has length at least $\theta\beta\sum_{j:\,s_j<c}M_{aj}$, which we reserve as labelled low durations. The further remainder will be called extra time. Summed over all bins it is nonnegative and bounded by
$$
 E_N\le T-\theta\beta (T^+-4q)+2e\theta\beta(1+2q)+o_N(1)
        \le 12q+o_N(1). \tag{8}
$$
Rounding loses $o_N(1)$ because the finite program stays fixed.

## 6. Realizing the high pieces

For its actual time interval let $y$ decrease linearly from $r_i-e$ to $l_i+e$ at speed $N/\beta$. Interpolate $U$ linearly from the two original endpoint data as a function of $y$. Use the affine interpolation of the following *transformed endpoint values* on the original interval as the actual scaled aim:
$$
 \widetilde U^\pm=\min\left\{\lambda,\,
              \frac{\beta\tanh s_j}{\tanh s_0}U_i^\pm\right\}.
$$
The multiplier is at most one by concavity and $s_0\ge\beta s_j>0$. Hence clipping changes either scaled aim by at most $h$. Start at $s_0+\beta(r_i-e)/N$ and solve (2) with the transformed aim divided by $N$. The solution stays within $2\lambda L/N^2$ of $s_0+\beta y/N$ by (2). This estimate holds up to any first exit, so the following margins give existence on the whole closed interval by the ordinary smooth ODE theorem. The solution stays inside its cell by trimming. Also
$$
 s\le\beta(s_j+h)\le S(t_a)+5h-qc,\qquad
 S(t)\ge S(t_a)-3h .
$$
These are strictly separated. Positivity follows from $s_0\ge\beta c$.

For pieces in the same copy, take an arbitrary point of the earlier piece and any point of the later one. Equation (3) gives, uniformly,
$$
 N(\sigma(v)-s_0)=\beta\{y+U(y)b_j(w_{a_p}-w_{a_i})\}+\delta,
 \qquad |\delta|\le 25\Lambda h+o_N(1). \tag{9}
$$
Indeed $|t-t_{a_i}|,|v-t_{a_p}|\le3h$, so each $w$ replacement costs at most $7h$. Replacing the earlier hyperbolic tangent by $\tanh s_0$ costs $O(L/N)$, after which the multiplier cancels it. The clipping error is at most $h$ in the interpolated control, and the remaining tangent approximation costs at most $h$ in its factor. The errors in the graph coordinates after scaling are $o_N(1)$.

Since the expression in braces is affine, (4) holds for it on the full interval. The later graph has scaled range inside $[\beta(l_p+e),\beta(r_p-e)]$ up to $o_N(1)$. The margin $\beta(e-\gamma)-25\Lambda h$ is positive. Thus the ray passes strictly on the required side. Distinct cells are separated by guards larger than any ray drift. The argument is independent of the order between different cells.

## 7. Filling every remaining interval

Use one point-aimed piece per positive labelled low duration in each real time bin, and one for the extra time there if positive. Their positions in time can be arbitrary within the unfilled part of the bin. Assign them **in space** consecutive downward intervals starting at $\beta c-q$, sorted by decreasing low label $s_j$, with the extra pieces last. On each piece $s'=-1$, $U=0$. Its length in $s$ equals its duration. By (7)–(8) the bottom is at least $\beta\cdot0.78-q-12q-o_N(1)>0$, and the top is less than $1.5<S(0)$. For any labelled piece its lowest coordinate is at least
$$
 \beta c-q-\theta\beta M[s_j,c)\ \ge\ \beta s_j-q\ \ge\ s_j-3q .
$$
A ray from a low or extra piece has constant $s$ strictly inside its own assigned interval for an interior launch. It therefore misses all other such closed pieces, including endpoints, and stays below all high intervals in the $s$ coordinate. High rays never decrease their coordinate. There are at most $\theta(1+2q)N$ high pieces and a fixed finite bound on the number added here, so the layout has at most $N$ facets eventually. Equations (2)–(3) give one reflection for every interior launch. The vertical incoming line meets only its own graph and the outgoing line moves strictly to the right. Passing to $x$ gives exactly the required partition.

On a high piece $s\ge\beta s_j\ge s_j-3q$, so for both kinds of labelled pieces the actual density is at most $C_{aj}+12q+25h+o_N(1)$. Each labelled mass used is bounded by its program allocation. Extra time costs at most $4E_N$ since $U=0$. This proves
$$
 \limsup_N J_N(\lambda/N)\le P_k+100q .
$$
Together with (6) this squeezes the limsup and liminf together as $k$ increases and proves (1). The order of operations matters. For each requested accuracy the program is fixed once, and the construction works for every sufficiently large $N$. We now quantify the facet threshold. The number of variables in the program itself can still be extremely large.

## 8. An explicit finite-facet bound

Fix integers $k\ge100$ and $\Lambda\ge1$. Use the specific choices
$$
 q=1/k,\qquad L=100\Lambda k,\qquad h=1/(1000\Lambda k^2).
$$
For every $0\le\lambda\le\Lambda-1$ and every integer $N$ with
$$
 N\ge 10^9\Lambda^3 k^5
 \tag{10}
$$
we claim
$$
 P_k(\lambda)-30h\le J_N(\lambda/N)\le P_k(\lambda)+100q,\qquad
 |J_N(\lambda/N)-F(\lambda)|\le101/k. \tag{11}
$$
Here $F(0)$ denotes the point-receiver limit. The proof of (1) applies unchanged at zero, clipping every recovered aim to zero. The same also follows from (11)'s two inequalities for $J_N$ alone. Taking $k=\lfloor(N/(10^9\Lambda^3))^{1/5}\rfloor$ when it is at least 100 gives the asserted bounded-interval rate. The threshold in (10) is deliberately conservative.

**Remainders.** Under (10),
$$
 2L/N\le qh,\quad 2\Lambda L/N\le h,\quad
 2\Lambda^2/N\le h,\quad 2\Lambda/N\le h,\quad \lambda/N\le1/4.
$$
In (3) let $z=\log(1+uw(v))-\log(1+uw(t))$. The derivative at zero of $\operatorname{arsinh}(e^z\sinh s)$ is $\tanh s$ and its second derivative has magnitude at most one. Since $0\le z\le u$ and $|\log(1+a)-a|\le a^2/2$ for $a\ge0$, the scaled remainder in (3) is bounded by $2\Lambda^2/N$. The density against $dt$ at fixed $(t,s)$ is
$$
 d\left(\sqrt{(d+u)^2+d^2\sinh^2 s}-d\sinh s\right).
$$
Its derivative in $u$ lies in $[0,2]$. It therefore lies between $C(t,s)$ and $C(t,s)+2\lambda/N$.

**Finite extraction.** Apply §4 directly to an arbitrary admissible layout. On a retained piece $|s-s_j|\le2h$ and $|t-t_a|\le h+2L/N\le3h$. At the starting point $s_j\le s<S(t)\le S_a+h$, including the case of a clipped negative cell edge. Replacing the two values of $w$ in (3) costs at most $14h$ in their difference, and $|\tanh s-b_j|\le3h$. As $|w(v)-w(t)|\le1$, the scaled error is at most $17\Lambda h+h<\gamma$. Thus (4) holds. Multiply all extracted weights by $1-q$. Both budget overruns of at most $2L/N$ per bin disappear since $(1-q)(h+qh)\le h$. The count constraint holds as $T/L\le q/100$. The retained mass satisfies
$$
 W\ge (1-q)((1-2\lambda/N)T-q(1+T/L))\ge T^+-4q .
$$
Indeed the loss from $T^+$ is at most $3h+0.7q+q(1+q/100)$. The sampled cost exceeds the actual density by at most $8(3h)+4(2h)+h=33h$ per unit of time. Every reduction of mass can only reduce the sampled cost. Since $33T<30$, taking the infimum proves the first inequality of (11).

**Rounding with few patterns.** The number of possible patterns can grow very rapidly. Two facts control the loss independently of this number.

1. Take an optimum at a vertex of the master program (5). Its support has size at most $3/h+T^+/h+2\le4/h$. Indeed with more positive columns than rows other than nonnegativity, a nonzero linear dependence gives small perturbations of either sign preserving all row values.
2. For *one* pattern, split the time labels $t_a$ into at most $4\Lambda k$ groups using half-open windows of width $q/(4\Lambda)$ on $[0,1)$. For any two in one window the magnitude of the drift in (4) plus $\gamma$ is at most
$$
 \Lambda(2q/(4\Lambda)+2h)+50\Lambda h<3q/4 ,
$$
since $\widehat\lambda\le\Lambda$. Consequently either $r_i\le l_p+3q/4$ or $l_i\ge r_p-3q/4$. Trimming $3q/4$ from the right end of each interval makes their interiors pairwise disjoint within that window. Each retains at least one quarter of its length. The original lengths in the window thus sum to at most $4L$, so $\sum_iD_i\le16L\Lambda k$ in the entire pattern.

In §5 only high patterns need integer copies. Replacing $\theta N f_P$ by its floor costs at most
$$
 \frac{4}{h}\frac{16L\Lambda k}{N}=\frac{6400000\,\Lambda^3 k^4}{N}<q
$$
in total duration. Hence the actual extra time satisfies
$$
 E_N\le T-\theta\beta(T^+-4q)+2e\theta\beta(1+2q)+q
 \le 0.7\cdot 6q+4q+2q^2(1+2q)+q<10q.
$$
The count of fillers is at most $(1.5/h+1)T^+/h\le 2/h^2\le qN$. We have $\theta(1+2q)+q<1$. This enforces the facet budget. The lower edge in §7 stays above $\beta\cdot0.78-q-10q>0$.

**Physical margins and cost.** In §6 the scaled graph error is at most $2\Lambda L/N\le h<\beta e$. Thus each high graph remains inside its cell. The ceiling test uses $qc>8h$ from (7). In (9) the scaled graph and Taylor errors each cost at most $h$. Replacing $\tanh s$ by $\tanh s_0$ costs at most $\Lambda L/N$, clipping costs at most $h$, and replacing $\tanh s_j$ by $b_j$ costs at most $\Lambda h$, all using the true $w$ difference. The last replacement of the two $w$ values costs at most $14\Lambda h$. Together these are bounded by $20\Lambda h$. The later graph costs at most another $h$. The margin $\beta(e-\gamma)>20\Lambda h+h$ gives strict separation. Guards work since drift is at most $\lambda/N$. For every labelled piece $s\ge s_j-3q$ and $|t-t_a|\le3h$. Its density is at most $C_{aj}+12q+26h$. Hence the total delay is at most
$$
 P_k+(12q+26h)T+4E_N\le P_k+100q .
$$
This completes the finite bounds. Both $F$ and the finite value belong to the same interval of length $100/k+30h\le101/k$.

## 9. Convexity from a common program with a variable count bound

The original programs vary the interval of admissible controls with $\lambda$. Mixing their solutions directly need not preserve the optical constraints. Instead, for a physical aperture $b=\rho/N$ with $\rho>0$, put
$$
 R=1/b=N/\rho .
$$
Magnify angles by $R$, use controls $U=Ru\in[0,1]$ and normalize cell counts by $R$. The facet budget divided by $R$ now equals $\rho$. The magnification can be real. Only the physical number of facets must be integral.

Fix rational $0<a<A$ and allow $a\le\rho\le A$. For each $k$ build just **one** list of vertex patterns by §3 with the §8 mesh for $\Lambda=2$, unit control bound $\widehat\lambda=1$ and common rational choices for all other data. In (5) change only the count and lower mass constraints to
$$
 \sum_P m(P) f_P\le \rho+2q,\qquad W\ge T^+-(A+3)q.
 \tag{12}
$$
Call the minimum $Q_k(\rho)$. We show that for all sufficiently large $k$ it is finite and
$$
 Q_k(\rho)-30h\le F(\rho)\le Q_k(\rho)+O_{a,A}(q). \tag{13}
$$

For the first bound, repeat §4 with magnification $R$. The physical slope error is at most $2/R$ and (3) holds with $R$ and the unit control bound. There are at most $\rho R+RT/L$ pieces after the common cut. Their count divided by $R$ is at most $\rho+T/L$. After deletion their total normalized length is at least
$$
 (1-2/R)T-q(\rho+T/L).
$$
For each fixed $k,\rho$ pass to the limit in the finite vector of weights along a liminf subsequence as $N\to\infty$. The space and time bounds follow exactly as in §4, and $T^+-T\le2h$ implies the required mass bound in (12). This proves feasibility and the first inequality, with unchanged cost error.

For the other direction, fix $\rho$ and an optimizer. Keep $\beta,e$ and set $\theta=1-(5+3/a)q$. For sufficiently large $k$, $0<\theta\le1-5q$ and
$$
 \theta(\rho+2q)\le \rho-q.
$$
Make $\lfloor R\theta f_P\rfloor$ copies of high patterns. All spatial lengths and durations in §§5–7 that were divided by $N$ are now divided by $R$, with aim divided by $R$ and guard width $4/R$. The common count budget leaves at least $qR$ facets for fillers. Their number is bounded for fixed $k$ independently of $R$. The cut (7) still works since the upper time constraints still imply $W\le T^+$. The bounds on the high pieces use only the unit control bound, the cell geometry and $\theta\le1-5q$. In particular the errors after magnification are at most $25\Lambda h+o_R(1)$ in (9), with $\Lambda=2$. The changed count and mass constraints give
$$
 E_N\le T-\theta\beta(T^+-(A+3)q)
          +2q^2\theta\beta(A+2q)+o_R(1)
       =O_{a,A}(q)+o_R(1).
$$
Here the floor loss vanishes as $R\to\infty$ for fixed $k$. Thus for large $k$ and then large $R$ the low strip has positive bottom, at least $0.78\beta-q-E_N$. Sorted low pieces have the same lower coordinate guarantee $s_j-3q$. The cost bound of §7 proves (13) after $N\to\infty$.

A convex combination of two feasible weight vectors is feasible at the corresponding convex combination of budgets. All costs are linear. Hence $Q_k$ is convex and nonincreasing on $[a,A]$. Passing the convexity inequality to the limit in (13) proves convexity of $F$ throughout $(0,\infty)$. The argument needs no uniformity of the rounding limit in $R$ as $k$ varies.

## 10. Corrected zero-width limit and uniform control

**Correction.** We withdraw the value $7/[3(\sqrt{37}+6)]$ and the lower bound that used it. The review of this submission pointed out the incorrect rearrangement in §6 of the [Zhang–Cui note](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md). With $s$ increasing, $d^2$ and $e^{-s}$ decrease together. This pairing maximizes their integral at fixed distributions. We need a lower bound instead. We use the upper wall at *every* earlier time. Define $F(0)=\lim_N J_N(0)$, whose existence also follows by nesting admissible classes with at most $N$ facets and nonnegativity. Section 8 includes this endpoint.

**Prefix estimate.** Let
$$
 B(t)=e^{-S(t)}(e^t-1),\qquad H=\int_0^T d(t)^2\,dB(t),
 \qquad \delta=Nb/2+2bT.
$$
For $0\le b\le1/4$, take any layout with at most $N$ facets. Fix a prefix $[0,t]$ and any level $z$. In each facet intersect that prefix with $\{s\ge z\}$. By (2), with $\lambda/N=b$, this gives one interval or the empty set. Its image in the viewing coordinate has length at least $(1-2b)$ times its time length. The image is contained in $[z,S(t)]$ whenever it is nonempty.

On a pair of nonempty pieces in time order, an earlier ray can drift upwards by at most
$\log[(1+uw(v))/(1+uw(v_0))]\le b/2$ between launch at $v_0$ and arrival at $v$, by (3) and $1/2\le w\le1$. If the earlier rays have smaller viewing coordinate than the later graph, the earlier maximum is at most the later minimum because the ray coordinate can only increase. In the opposite ordering the earlier minimum is at least the later maximum minus $b/2$. The sign is constant on the product of the two open facets by §2 and the no-contact condition. Zero-length pieces may be omitted. Extrema follow by taking one-sided limits. Cutting $b/2$ off the top of *each* range and discarding shorter ones therefore leaves disjoint interiors, regardless of the pairwise orderings. It follows that for $z\le S(t)$,
$$
 |\{v\le t:s(v)\ge z\}|
 \le \min\{t,S(t)-z+Nb/2+2bt\}.
$$
Indeed, writing $m$ for the time measure in question gives $(1-2b)m-Nb/2\le S(t)-z$, and $m\le t$. For larger $z$ the left side is zero. Thus the tail mass on the prefix is bounded above by the tail of Lebesgue measure on $[S(t)-t+\delta,S(t)+\delta]$, of the same mass $t$. For $z\le S(t)$ the comparison tail equals $\min(t,S(t)-z+\delta)$. Integrating the complementary distribution against $e^{-z}\,dz$ for $z\ge0$ gives
$$
 A(t)=\int_0^t e^{-s(v)}\,dv\ \ge\ e^{-\delta}B(t).
$$
By §2 the true density is at least $d^2 e^{-s}$. As $(d^2)'<0$, integration by parts gives
$$
 J\ge d(T)^2 A(T)-\int_0^T (d^2)'A\,dt\ \ge\ e^{-\delta}H .
$$

**Point layouts attaining the bound in the limit.** Divide $[0,T]$ into $m$ equal bins of length $h=T/m$. In each bin $[a,c]$ use two consecutive facets, each descending with $s'=-1$ from the top to the bottom of its respective interval
$$
 [S(a),S(c)]-2h,\qquad [S(c)-c,S(a)-a]-2h.
$$
Since $0<S'=6/\sqrt{36+d^2}<1$, both lengths are positive and sum to $h$. The ranges in the first family partition an interval above $S(0)-2h$ and the second family does the same below that level. Their interiors are all disjoint. Both ranges lie strictly between zero and $S(a)$ for large $m$, using $S(T)>T$ and $S(c)-S(a)<h$. Section 2 realizes the graphs with $u=0$. A ray launched in an interior has constant viewing coordinate in the interior of just one range, so it also clears every other endpoint. The two ranges before translation form the parts added when $[S(a)-a,S(a)]$ expands to $[S(c)-c,S(c)]$. The integral of $e^{-s}$ on the bin is exactly $e^{2h}(B(c)-B(a))$ by integrating on these two intervals. The oscillation of $d^2$ on a bin is at most $8h$. Hence the costs tend to $H$, giving $F(0)=H$ (about $0.19241309$).

As a strict check, $S(t)>S(T)-T+t$ for $t<T$, so $B(t)< e^{T-S(T)}(1-e^{-t})$ for $0<t<T$, with equality at both endpoints. Integration by parts with $d^2$ shows $H$ is strictly below the integral for this comparison prefix, namely $7/[3(\sqrt{37}+6)]$.

**Evaluation and a finite check.** Write $x=d(t)$ and $R(x)=\sqrt{36+x^2}$. Then $B(t)=(2-x)/(R(x)+6)$. Integration by parts gives
$$
\begin{aligned}
H&=\sqrt{37}-6+2\int_1^2\frac{x(2-x)}{R(x)+6}\,dx\\
 &=\sqrt{37}-6+4\left[R(x)-6\log(R(x)+6)\right]_1^2
       -2\int_1^2(R(x)-6)\,dx .
\end{aligned}
$$
Here $\int R(x)\,dx=(xR(x)+36\operatorname{arsinh}(x/6))/2$ up to a constant. The file [finite.py](finite.py) encloses $H$ between $0.1924130897002$ and $0.1924130897003$ by rational bounds. Only the exact integral enters the proof.

The following separate 256-facet example checks the direction of the correction without any large-$N$ extrapolation. It uses the reviewer's observation about disjoint ranges with a different choice of partition. Let $r=10031/10000$, $h=\log r$, $t_i=ih$ for $0\le i<224$ and $t_{224}=T$. The last step belongs to $(0,h)$ since $r^{223}<2<r^{224}$. Put $S_i=S(t_i)$ and $L_i=S_i-t_i$. The symbol $r$ here is local to this example.

Group seven consecutive time steps, from index $i$ to $j=i+7$, for $i=0,7,\ldots,217$. Over $[t_i,t_j]$ use first the range $[L_j,L_i]$, then the seven ranges $[S_l,S_{l+1}]$ for $i\le l<j$ in order. Translate every range down by $h$. Traverse each at speed $s'=-1$, with point aim. The lengths add to $t_j-t_i$. All interiors are disjoint, and the lowest ordinate is $S(T)-T-h>0$. The lower facet starts strictly below $S_i$. The upper facet indexed by $l$ starts at
$$
  t_j+S_l-S_j\ge t_l,\qquad S_{l+1}-h<S_l .
$$
Thus it too is strictly below the ceiling throughout. The clearance argument above applies to all endpoints.

For a range $[\log V,\log U]$ before translation and a start time $\log X$, its cost is
$$
 \int_0^{\log(U/V)}4X^{-2}e^{-2v}\,(r/U)e^v\,dv
   =\frac{4r(U-V)}{X^2 U^2}.
$$
Use $X_i=e^{t_i}$, $Y_i=3X_i+\sqrt{9X_i^2+1}$ and $Z_i=Y_i/X_i$. The lower facet has $(X,U,V)=(X_i,Z_i,Z_j)$ and the upper ones use $(X_jY_l/Y_j,Y_{l+1},Y_l)$. The resulting cost is in $[0.1930384861274,0.1930384861275]$, strictly below the withdrawn $7/[3(\sqrt{37}+6)]>0.1931$. This is a feasible cost, with no claim of optimality at 256 facets.

[The certificate](finite.txt) uses integer square roots with outward rounding for the layout and the endpoint. For the latter it bounds $\log x$ by summing $2\sum_{k=0}^{23} z^{2k+1}/(2k+1)$, $z=(x-1)/(x+1)$, for the two positive log ratios $1\le x\le 2$. The omitted tail is between zero and $2z^{49}/(49(1-z^2))$.

**Continuity and Lipschitz bound.** Put $b=\lambda/N$ in the prefix estimate and use inclusion of the point layouts. Passing to the limit at fixed $\lambda$ yields
$$
 e^{-\lambda/2}F(0)\le F(\lambda)\le F(0).
$$
This proves continuity at zero and extends convexity from §9 to the closed half-line. Secant slopes increase as either endpoint increases. The slope from zero to any positive argument is at least $-F(0)/2$. Thus
$$
 0\le F(x)-F(y)\le (F(0)/2)(y-x)\qquad (0\le x<y).
$$

**Positive-width comparisons.** For the next two consequences we use only the separate bounds on $J_N(b)-J_g$ for $b>0$ from the end of §7 and §§8–13 of the Zhang–Cui note. The lower estimate uses the excess above the geometric envelope and the upper estimate uses a layout with angular reuse. For the lower estimate, set $R_N=\min(1,\max(N^{-1/2},(Nb)^{-1}))$. The short-bin packing argument in their §8 uses the height and offset estimate at the end of §7. For the upper estimate, §§9–13 use intermediate foci when $R_N\le10^{-5}$. For larger $R_N$, the single facet $s=1.5-t$ has delay below one. This identifies a feasible fallback without any assertion about its optimality. These arguments are independent of the point rearrangement. With $J_g=\int_1^2(\sqrt{36+d^2}-6)\,dd$, those bounds at $b=\lambda/N$ yield
$$
 10^{-11}\min(1,1/\lambda)\le F(\lambda)-J_g\le 10^5\min(1,1/\lambda)\qquad(\lambda>0).
$$
Equality $F(x)=F(y)$ for some $x<y$ would force a constant right tail by convexity and monotonicity, contradicting these two estimates. Thus the profile decreases strictly.

Finally, let $k\ge100$ and $N\ge 8\cdot 10^9 k^8$. Take $\Lambda=k+1$. For $Nb\le k$ the bound (11) holds since $(k+1)^3\le8k^3$. For $Nb>k$ the two numbers $F(Nb)$ and $J_N(b)$ both belong to $[J_g,F(k)+101/k]$. Indeed inclusion gives $J_N(b)\le J_N(k/N)$ and $J_g$ is a pointwise integrated lower bound. Thus
$$
 \sup_{0\le b\le1/4}|J_N(b)-F(Nb)|
 \le 101/k+F(k)-J_g\le 100101/k .
$$
Choosing $k=\lfloor(N/(8\cdot10^9))^{1/8}\rfloor$ for sufficiently large $N$ proves the all-width rate. The first bound in this display separates the effect of the transition tail from the finite-facet argument in §8.
