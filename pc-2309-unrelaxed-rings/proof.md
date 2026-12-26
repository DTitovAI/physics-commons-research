# Locality for the unrelaxed TerracedZonal construction

## 1. Statement and the circular interaction

We use [Kabra et al., arXiv:2611.15783](https://arxiv.org/abs/2611.15783), specifically the construction of Section 2, Algorithm 1a with Appendix C.2, and the classical eta value used in Appendix E. The claim proved here is their assumption (A) of Section 4.3. All results are for the configuration **before** latitude relaxation.

Write $L=\sqrt N$, $c_0=\sqrt{2\pi\sqrt3}$, $\theta=\arccos(1-2/N)$, $K=\max(1,\operatorname{round}((\pi-2\theta)L/c_0))$, $\delta=(\pi-2\theta)/K$ and $\theta_i=\theta+(i-1/2)\delta$. Index from the south pole. The ideal populations are
$$
 y_i=N\sin(\delta/2)\sin\theta_i,\quad 1\le i\le K.
$$
Indeed the two caps have mass one each. Write $J(m)=\sum_{m_i\ne m_{i+1}}(y_i+y_{i+1})/2$,
$$
 S(m,y)=\frac{(m-y)^2}{4y^{1/3}m^{2/3}},\quad
 F_\lambda(m)=\sum_i S(m_i,y_i)+\lambda J(m),\quad
 c=\log(1+e^{-\pi\sqrt3}),\quad
 c_*=\sum_{d\ge1}d\log(1-(-1)^de^{-\pi\sqrt3 d}).
$$
The program minimizes $F_c$ in the given windows. The output after count repair is denoted by $m$. Add singleton poles. For a ring of mass $m_i$ let $t_i$ be the cumulative population through its midpoint, including the earlier pole. Then $z_i=(2t_i-N)/(N-1)$ and $\xi_i=\operatorname{arctanh}z_i$. The offsets $\phi_i$ in turns increase by $1/(2\operatorname{lcm}(m_i,m_{i+1}))$ across an edge.

**Theorem.** For unordered pairs and natural logarithms,
$$
 E(X_N)=\left(\tfrac14-\tfrac12\log2\right)N^2
 -\tfrac N4\log N+\tfrac{C_{\rm BHS}}2N+F_{c_*}(m)+o(L^{4/3}),\qquad
 C_{\rm BHS}=2\log2+\tfrac12\log(2/3)+3\log\frac{\sqrt\pi}{\Gamma(1/3)}.
$$

For two distinct nonpolar rings $i<j$, squared chord distance factors as
$(1-z_i)(1+z_j)|1-e^{-(\xi_j-\xi_i)}e^{i\alpha}|^2$
for longitude difference $\alpha$. The differences run over a translated grid of size $l=\operatorname{lcm}(m_i,m_j)$ with multiplicity $g=\gcd(m_i,m_j)$. Multiplying the linear factors gives, beyond the angle average, exactly
$$
 H_{ij}=-g\log|1-e^{-l(\xi_j-\xi_i)+2\pi i l(\phi_j-\phi_i)}|. \tag{1}
$$
For adjacent equal populations $M$ this is $-M\log(1+e^{-M(\xi_{i+1}-\xi_i)})$. For distance $d$ in one constant run replace the phase factor by $(-1)^d$. Poles have zero angular correction. We next justify summing these local expressions with precision finer than $L^{4/3}$.

## 2. A free minimum and the rounding window

All comparisons here start with **unrestricted** positive integers, without a total constraint. Put $j_i=\min(i,K+1-i)$. Uniformly $K\asymp L$, $\delta=c_0/L+O(L^{-2})$, $y_i\asymp j_i$, $y_i\ge5$ for large $L$, $|\Delta y_i|\le6$, $|\Delta^2 y_i|\le C/L$. Write $a$ for an unrestricted minimizer of $F_c$ (coercivity gives existence).

We will show for every maximal constant run of $a$, with label $M$, length $r$ and mean ideal count $\bar y$,
$$
 M\asymp y_i,\qquad |M-y_i|\le C j_i^{2/3},\qquad |M-\bar y|\le C. \tag{2}
$$
Resetting a single site to the nearest integer to $y_i$ costs at most $C y_i$ in new seams, so coercivity of $S(uy,y)/y$ at zero and infinity gives comparability. To prove the second bound let $D=|M-y_i|$ be large. On the run within $\lfloor D/48\rfloor$ steps of $i$, all deviations have the same sign and size at least $7D/8$. Move $M$ by $\lfloor D/2\rfloor$ toward $y_i$ throughout that interval. This stays on the same side of every ideal and saves at least $c' D^2/y_i$ per site by the uniform second derivative bounds $\partial_m^2S\asymp1/y_i$ on comparable arguments. If the interval is the entire run no seam can be added, a contradiction. Otherwise it has at least $D/48$ sites for large $D$ and at most two new seams of cost $O(y_i)$, giving the second bound. Finally
$$
 \partial_m S(M,y)=\tfrac16[2(M/y)^{1/3}-(y/M)^{2/3}-(y/M)^{5/3}]
 =\frac{M-y}{2M}+O(|M-y|^3/M^3).
$$
The quadratic term cancels. For large $M$, shifts of the entire run by either unit cannot decrease total stretch, since they add no seams. The second derivative bound gives $|\sum\partial_m S|\le Cr/M$. Substitution gives the last bound of (2), also immediate for bounded $M$.

In fact each unrestricted minimum lies strictly inside the prescribed windows for large $L$. Consider any sequence of runs, taking subsequences so the angle at a selected site converges. By (2) the variation of $\sin\theta_i$ on a run is $O(L^{-1/3})$, so its angular diameter tends to zero. At a limiting pole the second bound in (2) is $o(L^{2/3})$. At a limiting equator the slope is uniformly $o(1)$. If some deviation exceeds $\varepsilon L^{2/3}$, use all sites of that run within $A L^{2/3}$ steps for a fixed large $A$. A move by half that deviation as above saves at least $c'\varepsilon^2 L^{1/3}$ per site and adds at most $O(L)$ in seams. Either the run is exhausted or choosing $A$ sufficiently large contradicts minimality.

Otherwise $y_i/L\to Y=c_0\sin\alpha/2>0$ and the signed slope tends uniformly to $v=c_0^2\cos\alpha/2\ne0$. Here $r=O(L^{2/3})$. If $r=o(L^{2/3})$ use the mean bound. Otherwise pass to $r/L^{2/3}$ tending to a positive limit. Compare to splitting into halves labeled by their rounded means. On the whole run $S=(1+o(1))(M-y_i)^2/(4LY)$, and analogously on the halves. The ideal sequence differs from an arithmetic progression of step $v$ by $o(r)$ uniformly. Its sum of squared deviations about the mean is $(1+o(1))v^2 r^3/12$, reduced to one quarter on splitting, with a rounding cost $O(r)$ in the squared sum. Thus
$$
 v^2r^3\le(64c+o(1))L^2Y^2,\qquad
 \max |M-y_i|\le |v|r/2+o(L^{2/3}).
$$
Since $|v|Y^2\le\pi^2/\sqrt3$, the limsup of the maximum deviation divided by $L^{2/3}$ is at most $(8c\pi^2/\sqrt3)^{1/3}<0.60$. This sequential argument is uniform. The window half-width $0.65L^{2/3}+O(1)$ therefore admits an unrestricted optimum, so **every** window minimizer is also unrestricted. This rederives the needed bias control related to Lemma D.2 without assuming locality.

We record consequences. The initial count discrepancy is $O(L)$ by (2). For a prefix ending $j$ rings from a pole, counted from that pole, completed runs cost $O(j)$ in signed discrepancy. The incomplete run has length $O(j^{2/3})$ if $j\le K/4$ by (2) and the slope there (the run remains away from the equator by its vanishing angular diameter). Generally its length is $O(L^{5/6})$ since the oscillation of sine on an interval of length $u$ is at least a constant times $u^2$ for small $u$. Thus prefix discrepancy is $O(j^{4/3})$ near a pole and $O(L^{3/2})$ in general. Finally $F_c(a)=O(L^{4/3})$ by using blocks of length $\lceil R^{2/3}\rceil$ with rounded means on each dyadic range $R\le j_i<2R$ in each half. Each such range costs $O(R^{4/3})$.

## 3. Repair, including arbitrary legal endpoint choices

The rules in Appendix C.2 move a boundary by one ring leaving the donor nonempty, or change a whole run by one. Moves must preserve positivity, go in the required direction and not overshoot. The least signed increase in stretch per point is used. Only when none is available does a single endpoint peel occur. Runs are maximal, so equal neighbors coalesce. At every stage the total absolute change from $a$ is $O(L)$, since all edits have one sign. There are at most $O(L)$ moves. We prove
$$
 m_i\asymp j_i\quad(j_i>A\sqrt L),\qquad
 m_i=O_A(\sqrt L)\quad(j_i\le A\sqrt L),\qquad
 F_c(m)=\min F_c+o(L^{4/3}). \tag{3}
$$

**A cheap comparison move.** Take the strip $H\le i\le2H$ with $H=\lfloor L^{3/5}\rfloor$. The sum of absolute errors from $y$ there is $O(H^{5/3}+L)=O(L)$ throughout. A constant piece of length $r$ in this strip incurs at least $c'(r^2-1)$ absolute error by the slope bound below. The two pieces touching the ends therefore cover $O(\sqrt L)=o(H)$ sites. Pieces longer than $B L/H$ cover at most $C H/B$ sites. Sites with label outside a fixed comparability range about $H$ number $O(L/H)=o(H)$. For large fixed $B$ a whole run of length at most $B L/H$ with label comparable to $H$ is thus available. Its unit move has cost per point bounded above by a constant $C_0$ in either direction. Until the residual is at most $R_0=\lceil B L/H\rceil=O(L^{2/5})$, every chosen move satisfies that upper bound, with no endpoint peels.

**Population bounds up to this residual.** In an increasing repair, each starting label is at least a constant times $j_i$ throughout, and in a decreasing repair it is at most a constant times $j_i$. For an individual boundary edit the other inequality follows from the secant of $u\mapsto S(uy,y)/y$. Starting at $u\ge c'>0$, the cost per point of increasing to $v\gg1$ tends uniformly to infinity, by convexity and the secant from $c'$. For decreasing from $u\le C$ to $v\downarrow0$ use the secant from $C$ with the sign reversed.

For a whole run meeting index $i$ with $j=j_i>A\sqrt L$, it cannot extend to $j_k<j/2$ or $j_k>2j$ if its label is outside $[c_1 j,C_1 j]$ for sufficiently small $c_1$ and large $C_1$. Such an extension would require edits of order $j^2$ on the intervening comparable indices by (2), impossible for large fixed $A$. Thus an extreme run in this case has all its ideals comparable to $j$. A unit move farther out would then cost more than $C_0$ on average by the derivative formula. Choosing the constants with room for a unit step gives the stated comparability by induction.

For the polar upper bound in an increasing repair, take a run through $j_i\le A\sqrt L$ with label $M>B_1\sqrt L$. Fix a large $D$ and then $B_1\gg DA$. It cannot extend to any $j_k\ge M/D$, since then it covers all indices with pole distances between $M/(2D)$ and $M/D$ on that side, costing at least a constant times $M^2/D$ edits by (2) and the choice of $D$. If it does not extend that far, every $M/y_k$ exceeds a fixed large ratio, so a unit increase is too expensive. The individual boundary bound still applies. The final $O(L^{2/5})$ point edits do not affect any of the asserted orders.

**Stretch and jump bookkeeping.** Before this last part the net increase in stretch is at most $O(L)$ by the comparison move. Even the sum of all decreases site by site is $O(L)$ by convexity, bounded initial derivatives and monotonicity of edits. In particular, stretch on the polar set $j_i\le A\sqrt L$ before the last part is $O(L)$ by (2). In the last part at most $O(L^{2/5})$ sites change. On the polar set the stretch of any one site is at most $C(L^{2/3}+L^{5/6})$ by the population bounds and positivity. Elsewhere the derivative stays bounded. Thus polar stretch is $o(L^{4/3})$ and total stretch increases by at most $o(L^{4/3})$.

A boundary shift increases $J$ by at most a constant, and a whole move cannot increase it. For peels we need a count that charges short new runs less. Set $T=\lceil L^{1/5}\rceil$ and define
$$
 P_T=\sum_{\text{runs }I}\frac{\sum_{i\in I}y_i}{\max(T,|I|)} .
$$
Merging runs cannot increase this. Adding or removing an endpoint of a run costs at most $CL/T$ in absolute change, including a singleton birth. Also $|P_1-J|\le CL$ since the ideal counts are Lipschitz, the sum of run lengths is $K$ and the two end terms are bounded. From the first possible peel onwards there are at most $R_0$ moves. Immediately before the **last** peel with residual greater than $T$, every run of length at most $T$ must be ineligible for a unit move, hence of label one in a decreasing repair. Such runs lie in the polar set, where $\sum y_i=O(L)$. At this instant $P_1\le P_T+O(L)$. Starting from $P_T\le P_1$ at the first peel, this gives $J\le J(a)+O(L+R_0 L/T)$. After that instant at most $T+1$ peels occur, each costing $O(L)$, with all other moves costing $O(L)$ in aggregate. If no such last peel exists use the latter estimate directly. This proves (3) because both $R_0 L/T$ and $TL$ are $o(L^{4/3})$.

## 4. Interfaces visible at fixed ring distance

Call $j_i>A\sqrt L$ the bulk, increasing the fixed $A$ as needed. For any fixed positive integer $D$, the total jump weight in the bulk within $D$ indices of another jump is $o(L^{4/3})$. Here are details. For runs of length at most $D$ with a jump on either side, give each such run its left neighbor's label. Select a nonadjacent subfamily carrying at least half the sum of their left edge weights (alternate run indices). We can omit the $O_D(1)$ runs straddling the bulk cut or within $D$ of it at cost $O_D(\sqrt L)$. No new jump is made and each selected left edge disappears. The sum of added stretch is $o(L^{4/3})$. Indeed for any fixed $\epsilon>0$ the sites with $|m_i/y_i-1|>\epsilon$ have total bulk weight $O_\epsilon(L)$ by (2) and the edit budget. Their bounded neighborhoods have the same order. In these neighborhoods comparable labels cost at most $O_D(y_i)$ per site. Elsewhere the cost of copying the adjacent label is at most $O_D(\epsilon^2 y_i)$ for large $L$. Sum using $J=O(L^{4/3})$, then send $\epsilon$ to zero. By (3) even unrestricted improvements are $o(L^{4/3})$. This bounds all the specified left edges and also the right edges by Lipschitz continuity. The polar jump weight is itself $O(L)$.

For later use, the same exceptional-site estimate applies if one removes all edges within fixed distance of a site with $|m_i/y_i-1|>\epsilon$. In particular on the remaining bulk edges, two **unequal** labels at fixed distance have gcd at most their difference, which is $O_D(\epsilon y_i+1)$. No generic coprimality assumption is needed.

## 5. The actual aspect and the angle average

Define $\beta_i=m_i^2 N/(4\pi t_i(N-t_i))$, $\beta_0=\sqrt3/2$ (the subscript zero here denotes the reference shape). In the bulk,
$$
 t_i\wedge(N-t_i)\asymp j_i^2,\qquad
 \beta_i=\beta_0(m_i/y_i)^2(1+e_i),\qquad
 \sum_{\rm bulk}m_i e_i^2=O(L). \tag{4}
$$
Indeed the ideal cumulative midpoint including the pole is $t_i^0=N(1-\cos\theta_i\cos(\delta/2))/2$. Replacing it by $N(1-\cos\theta_i)/2$ costs $O(1)$. Then $y_i^2 N/(4\pi t(N-t))=N\sin^2(\delta/2)/\pi=\beta_0+O(L^{-1})$. The prefix estimates in Section 2 and $O(L)$ edits on either side give relative error $O(j_i^{-2/3}+L/j_i^2+L^{-1})$ for $j_i\le K/4$, and $O(L^{-1/2})$ otherwise. Choose $A$ large for comparability. Squaring and summing with weights $O(j_i)$ proves (4). In particular bulk aspects lie in a fixed compact subinterval of $(0,\infty)$.

Include both poles in sums in this paragraph, each of mass one. The angle-averaged part of the energy, retaining the exact energy within each ring, is
$$
 E_z=-\tfrac12\sum_i m_i\log m_i-\tfrac12\sum_i m_i[g(t_i)+g(N-t_i)],\qquad
 g(u)=(u-\tfrac12)\log\frac{2(u-1/2)}{N-1}
$$
with $g(1/2)=0$. This follows by collecting the two factors in Section 1 and using the unit-circle Vandermonde product $m^{m/2}$ times $(1-z^2)^{m(m-1)/4}$ within a ring. In particular the coefficient of $\log(1+z_i)$ is $-m_i(t_i-1/2)/2$.

For $1/2\le u\le N$ expand
$$
 g(u)=f(u)+u/N-\tfrac12-\tfrac12\log(2u/N)+O(1/u+1/N),\quad f(u)=u\log(2u/N).
$$
The weighted remainder costs $O(\log N)$ because $\sum m_i/t_i=O(\log N)$ by integration over consecutive mass intervals after the first singleton. The linear part integrates exactly by midpoint quadrature. Replacing any logarithmic sum of this kind by its integral costs $O(L\log N)$ by monotonicity, maximum interval length $O(L)$ and direct integration at the first singleton.

For $f$, the integral on an interval of length $m$ and midpoint $t$ exceeds its midpoint approximation by $m^3/(24t)+O(m^4/t^2)$ in the bulk by Taylor's formula. These errors sum to $O(L)$ by (3)–(4). On polar intervals the entire midpoint error is $O(m^3/t)$ even at the origin by scaling $u/t$ (the dimensionless quotient extends continuously at zero relative width and is bounded up to $m/t=2$). Their sum is $O(L\log N)$ by the polar maximum mass squared and the same harmonic sum. All statements apply also with reversed order.

Now $\int_0^N f=N^2(\log2/2-1/4)$ and the integral of the other three explicit terms of $g$ is $N(1-\log2)/2$. Insert
$\log m_i=\tfrac12[\log N+\log(\pi\beta_i)+\log(4t_i(N-t_i)/N^2)]$,
defining aspects also for the poles in this identity. The last logarithm integrates to $2N(\log2-1)$ and cancels the linear constant. Omitting polar logarithmic aspect terms costs $O(L\log N)$ by their total mass $O(L)$. We get
$$
 E_z=(\tfrac14-\tfrac12\log2)N^2-\tfrac N4\log N+
 \sum_{\rm bulk} m_i\left[-\tfrac14\log(\pi\beta_i)+\tfrac{\pi}{12}\beta_i\right]+O(L\log N). \tag{5}
$$

## 6. The angular sum

First, pairs touching the polar set have total absolute correction $o(L^{4/3})$. On each end enlarge that set to $j_i\le A'\sqrt L$ for a sufficiently large fixed $A'$. In this enlarged set all masses are $O(\sqrt L)$ and the cumulative mass from that end is $O(L)$. Any pair from the original end to beyond the enlargement has $|\Delta\xi|\ge c'>0$ by (4) and the explicit log ratio for $\xi$. For such pairs with a bulk partner, $l\gtrsim\sqrt L$, giving exponential smallness. Between opposite polar ends each correction is $O(1)$ since $g\le l$, hence $O(L)$ altogether.

For pairs within one enlargement orient the indexing from its pole. Write $F(x)=-\log(1-e^{-x})$, positive decreasing and integrable on $(0,\infty)$. For fixed $i$ and later $k$ there,
$$
 |H_{ik}|\le g F(c' m_i (t_k-t_i)/L)
$$
by the log derivative, where the midpoint is now measured from that pole. Using $g\le m_i$ gives a row sum $O(\sqrt L\,m_i\log L)$. Using $g\le m_k$ gives $O(L/m_i)$ since $t_k-t_i\ge\frac12\sum_{i<b\le k}m_b$ and the resulting right-endpoint sum is bounded by the integral. The geometric mean of the bounds, summed over $O(\sqrt L)$ rows, is $O(L^{5/4}\sqrt{\log L})$.

For bulk endpoints $i<k=i+d$, each neighboring log-radius increment along the path is comparable to $1/j_b$ at its starting site by (3)–(4) and $\xi(t)=\frac12\log((t-1/2)/(N-t-1/2))$. The maximum of $j_b$ along the path is at most twice the larger endpoint distance from a pole if the endpoints are in the same half or if either distance is at least $K/4$ (up to harmless rounding). In the other case the path crosses the middle and the endpoint labels alone need not be large enough to guarantee an exponent proportional to $d$. However then $|\Delta\xi|\gtrsim1$ and $l\gtrsim\sqrt L$. Discard all such pairs with exponentially small total error. For all remaining bulk pairs $l|\Delta\xi|\gtrsim d$ and $|H_{ik}|\le C\min(m_i,m_k)e^{-c'd}$.

Use as a reference for **every** bulk starting ring $i$ and $d\ge1$ the term
$$
 -m_i B_d(\beta_i),\qquad B_d(\beta)=\log(1-(-1)^d e^{-2\pi d\beta}).
$$
Terms without a bulk endpoint on the right contribute $O(L)$ in absolute sum since there are at most $d$ starting sites for each $d$. The discarded long pairs have negligible reference sum too. For a path inside a single run with $d\le j_i/4$,
$$
 \left|m_i(\xi_{i+d}-\xi_i)-2\pi d\beta_i\right|\le C d^2/j_i
$$
by differentiation over the mass length $d m_i$, using (4). Specifically replacing $t-1/2,N-t-1/2$ by $t,N-t$ in the initial derivative costs $O(j_i^{-4})$ and the second derivative is $O(j_i^{-4})$ along the segment. Both exponents are bounded below by a positive multiple of $d$. By (1) the absolute energy error is $O(d^2 e^{-c'd})$ per such pair, hence $O(L)$ in total. The larger distances $d>j_i/4$ have negligible sum by exponential decay.

For paths crossing a jump and $d$ fixed, Section 4 lets us ignore multiple crossings at total cost $o(L^{4/3})$. Indeed each affected edge occurs in at most $d$ paths and nearby weights are comparable. We may likewise discard paths with endpoints of relative label error exceeding $\epsilon$. Across a single jump the endpoint labels differ, so $g\le |m_i-m_{i+d}|\le C_d(\epsilon y_i+1)$ there. Hence the actual interactions cost $O_d(\epsilon J+L)$ in absolute value. By (4) and its pointwise error bound, outside $j_i\le A_\epsilon\sqrt L$ we have $|e_i|\le\epsilon$ for large $L$ with fixed sufficiently large $A_\epsilon$. The additional excluded range costs $O_\epsilon(L)$ at fixed $d$. Thus each lost reference term contributes
$((y_b+y_{b+1})/2)\,B_d(\beta_0)$
to actual minus reference at its crossed edge $b$, up to $O_d(\epsilon y_i+1)$. Each isolated edge supplies $d$ paths, apart from the negligible end ranges just bounded. Send $\epsilon\downarrow0$. For summability, assign each crossing path to one crossed edge. There are at most $d$ paths per edge and the starting mass is $O(y_b+d)$. Hence both reference and actual tails, outside the already discarded long pairs, are bounded at distance $d$ by $C d(1+d)e^{-c'd}J$. Since $J=O(L^{4/3})$ one may truncate first and then send the truncation to infinity. Consequently
$$
 \sum_{i<k}H_{ik}=-\sum_{\rm bulk}m_i\sum_{d\ge1}B_d(\beta_i)+c_*J(m)+o(L^{4/3}). \tag{6}
$$

## 7. The cancellation and the coefficient

Combine (5) and (6). The resulting shape function is
$$
 f_*(\beta)=-\tfrac14\log(\pi\beta)+\tfrac{\pi}{12}\beta-\sum_{d\ge1}B_d(\beta)
 =-\tfrac14\log(\pi\beta)-\log|\eta(1/2+i\beta)|.
$$
As in Lemma E.3 of the source, $f_*(\beta_0)=C_{\rm BHS}/2$ by the classical value $|\eta(e^{i\pi/3})|^2=3^{1/4}\Gamma(1/3)^3/(4\pi^2)$. For clarity, extending the last expression to the upper half plane with $\beta=\Im\tau$, it is modular invariant by the eta transformation law. The order-three stabilizer acts at its fixed point by a nontrivial rotation, so the gradient vanishes and the real Hessian is scalar. Since $\log|\eta|$ is harmonic, its contribution to the trace vanishes. Hence $f_*''(\beta_0)=1/(8\beta_0^2)$.

Write $u_i=m_i/y_i-1$. In the bulk, (2), (3) and the edit budget imply
$$
 \sum m_i u_i^2=O(L^{4/3}),\qquad \sum m_i |u_i|^3=O(L).
$$
Indeed the original relative error is $O(j_i^{-1/3})$ and the relative edits are bounded, with weighted absolute sum $O(L)$. By stationarity and bounded second derivatives on the compact aspect range, changing $\beta_i$ to $\beta_0(1+u_i)^2$ costs $O(\sum m_i(|u_i e_i|+e_i^2))=o(L^{4/3})$ by (4) and Cauchy–Schwarz. Now
$$
 m_i[f_*(\beta_0(1+u_i)^2)-f_*(\beta_0)]
 =m_i u_i^2/4+O(m_i|u_i|^3)
 = S(m_i,y_i)+O(m_i|u_i|^3).
$$
Polar mass is $O(L)$ and polar stretch is negligible by Section 3. This proves the locality formula.

For completeness one can also recover the coefficient without any repair regularity beyond (3). For each fixed $\lambda>0$ the unrestricted minimum satisfies
$$
 L^{-4/3}\min F_\lambda\longrightarrow
 C(\lambda)=\frac{3\lambda^{2/3}}{2\cdot24^{1/3}c_0}
 \int_0^\pi\left[(c_0^2\cos\alpha/2)^2(c_0\sin\alpha/2)\right]^{1/3}\,d\alpha. \tag{7}
$$
Here are details. The first two estimates of (2) hold for any fixed positive penalty by the same local comparisons. Partition the angles away from small fixed neighborhoods of the poles and equator into finitely many fixed intervals. In one interval let $Y_-,Y_+$ bound $c_0\sin\alpha/2$ and $v_-,v_+$ bound $|c_0^2\cos\alpha/2|$, all positive. Split runs at interval ends. A piece of length $r$ has sum of squared deviations at least $(v_- -o(1))^2(r^3-r)/12$ by the pairwise variance identity and the one-sign slopes. Its stretch is therefore at least $(1-o(1))v_-^2(r^3-r)/(48LY_+)$. Charge $(1-o(1))\lambda L Y_-$ per piece, losing $O(L)$ per interval for the last one. Divide by length and minimize the expression $A r^2+B/r$ with $A=v_-^2/(48LY_+)$ and $B=\lambda L Y_-$, discarding a total $O(1)$ linear correction. Conversely use equal blocks with rounded means and length rounded from $(B/(2A))^{1/3}$, now using $A=v_+^2/(48LY_-)$ and $B=\lambda LY_+$. The same variance identity gives the matching upper estimate with those endpoints, up to relative $o(1)$, $O(1)$ total mean-rounding error and $O(L)$ per interval for an incomplete block. Since $r\asymp L^{2/3}$ in the construction, the denominator approximation is uniform. At angular mesh tending to zero the two sums agree after normalization, with $L/c_0$ sites per unit angle to leading order. Omitted polar regions of width $\zeta$ cost $O((\zeta L)^{4/3}+L)$ by dyadic blocks and the equatorial region $O(\zeta L^{4/3}+L)$ by blocks of length $\lceil L^{2/3}\rceil$. Letting $\zeta\downarrow0$ proves (7).

By (3), $F_c(m)/L^{4/3}\to C(c)$. Comparing $F_{c\pm t}(m)$ with the two minima in (7) for $0<t<c$ and then taking $t\downarrow0$ squeezes $J(m)/L^{4/3}$ to $C'(c)$. Hence the coefficient for the energy excess is
$$
 C(c)+(c_*-c)C'(c)=\tfrac13(1+2c_*/c)C(c)\simeq0.026225 .
$$
This is relative to the specified baseline. No identification of the true minimum, guarantee after relaxation, or solution of Smale's seventh problem is used or inferred.
