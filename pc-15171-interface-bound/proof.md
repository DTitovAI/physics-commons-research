# Recovering the boundary layer in periodic hyperbolic packings

**Partial solution to [PC-15171](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15171).** All distances use curvature $-1$. Write $\Delta_n(r)$ for the invariant optimal coverage, $\Delta_n^{\rm per}(r)$ for the periodic supremum, and $V_n(r)$ for ball volume. The question asks whether their ratio is exactly one for every fixed $r>0$, as discussed in [Wackenhuth, §1.2](https://arxiv.org/pdf/2411.07139#page=2). We give an explicit, relative lower bound valid for all finite radii without a profinite approximation hypothesis. In particular,
$$
 \frac{\Delta_4^{\rm per}(r)}{\Delta_4(r)}>1-3r\qquad (0<r\le 1/100).
 \tag{1}
$$
For example at $r=1/100$ there exists a periodic packing of the **same** radius exceeding 97 percent of the invariant optimum. The ratio tends to one as $r\downarrow0$ in every fixed dimension. No assertion of equality for all fixed radii is made.

## The comparison for arbitrary radius

Fix $n\ge4$, $h=n-1$. For independent uniform directions with angle $\theta$ let $Z=\sin(\theta/2)$. Set
$$
 A(t)=\mathbb E\exp(2h\,\operatorname{arsinh}(Z\sinh t)),\quad
 W(t)=1/A(t),\quad c_n=2h\,\mathbb E Z .
$$
The function $W$ is the zero-cell hole probability for the ideal Poisson–Voronoi tessellation, see [D'Achille, Curien, Enriquez, Lyons and Ünel, Proposition 5.1](https://arxiv.org/pdf/2303.16831#page=34). We derive the needed joint law below. Write $H_n(u)$ for the Euclidean unit ball volume fraction above coordinate $u$ on its first axis. Put
$$
 B_n(r)=\min\{1,(n+2)2^{-1-n/2}\sqrt{1+2\sinh^2 r}\},\qquad
 K_n(r)=2^n B_n(r)\left(\frac{\sinh(2r)}{2r}\right)^h.
$$

Our comparison is
$$
 \frac{\Delta_n^{\rm per}(r)}{\Delta_n(r)}
 \ \ge\ W(r)+
 \int_0^r\frac{A'(t)}{A(2r-t)^2}
 \big[1-K_n(r) H_n(t/r)\big]_+\,dt . \tag{2}
$$
A short consequence useful in every dimension here is
$$\Delta_n^{\mathrm{per}}(r)/\Delta_n(r)>e^{-2(n-1)r}.$$
Indeed $0\le Z\le1$ gives $A(r)\le e^{2hr}$. The integral is strictly positive for every finite $r>0$ since $H_n(1)=0$ and $A'>0$. In particular this improves the estimate obtained by simply discarding a full strip of width $r$ at every cell boundary. The proof also gives (2) for the lower limit of optimal coverage ratios on **any** sequence of closed hyperbolic $n$-manifolds whose injectivity radii tend uniformly to infinity. Those manifolds need not depend on the optimizing law.

For fixed $n$ the right side of (2) is
$$
 1-c_n r\int_0^1\min(1,2^n B_n(0) H_n(u))\,du + O_n(r^2).
$$
Indeed $A(0)=1$, $A'(0)=c_n$, and the positive part is Lipschitz. This is a one-sided guarantee, not an expansion of the unknown optimal ratio.

## 1. Cutting into charts

Use closed hyperbolic manifolds $M$ of arbitrarily large injectivity radius, as in [Gil Fernández, Kim, Liu and Pikhurko, Lemmas 5 and 7](https://arxiv.org/pdf/2405.07818#page=9). Choose a chart radius $L\to\infty$ with injectivity radius greater than $10(L+4r)$, and Poisson sites on $M$ of intensity $\nu\downarrow0$ with $\nu V_n(L)\to\infty$. If the process is empty take no candidates. Use nearest-site cells with boundaries ignored where there are ties. Truncate each cell at distance $L$ from its site, keeping distances to the boundaries of the **untruncated** cells for all priority decisions. Each truncated patch fits isometrically into $\mathbb H^n$.

In every chart sample an independent copy of the same invariant radius-$r$ packing of positive intensity $\lambda$, and retain candidates in that patch. Its coverage is $\Delta=\lambda V_n(r)$. The charts can be placed by arbitrary measurable choices of frames, since their laws are invariant. Conditional on the sites the mean candidate count on each patch is $\lambda$ times volume. There are no conflicts within a patch.

Call the distance to the untruncated cell boundary the depth. For pairs from different cells at distance less than $2r$ keep a candidate only if it wins every such comparison, with larger depth winning and independent continuous marks breaking ties. The retained set is a packing. Any segment joining two cells must leave one and enter the other, so its length is at least the sum of the two depths. Thus all candidates of depth at least $r$ survive. We now recover an additional contribution from smaller depths.

## 2. The two nearest bisectors

Fix a test point $x$. If its nearest site lies within $L$, the cells and all competitors relevant within distance $2r$ of $x$ can be read in a single embedded chart. In fact every site competing there is within $L+4r$ of $x$. Its comparison to the nearest site is by a geodesic bisector. The distances from $x$ to the two closest such bisectors will be denoted $T_1,T_2$, and we only need distances up to $2r$. The nearest one gives the depth at $x$ when it is at most $2r$. A bisector need not bound an actual face to be counted as a competitor.

In the sparse limit, the probability of $T_1\ge r$ tends to $W(r)$, including the requirement that the first site be within $L$. The measure for
$$ T_1\in dt,\qquad T_2>2r-T_1,\qquad 0<T_1<r $$
converges weakly on this interval to
$$\frac{A'(t)}{A(2r-t)^2}\,dt .\tag{3}$$

To check this directly, write $a,b$ for radial distances to the first site and a competitor, and $\theta$ for the angle between them. In the hyperboloid model the distance $d$ to their bisector satisfies
$$
 \sinh d=\frac{\cosh b-\cosh a}
 {\sqrt{2(\cosh a\cosh b-\sinh a\sinh b\cos\theta-1)}}.
$$
Transform radial distance $b$ to Poisson mass $s'=\nu V_n(b)$. The first mass $s=\nu V_n(a)$ has exponential density $e^{-s}$ on the observable range. Other masses above $s$ form a rate-one Poisson process with independent uniform directions. For fixed $0<s<s'$ we have $b-a\to h^{-1}\log(s'/s)$ since $V_n(a)\sim C e^{ha}$. For almost every direction
$$\sinh d\longrightarrow\frac{\sinh(\log(s'/s)/(2h))}{Z}.$$
Consequently, conditional on $s$, the limiting cumulative intensity of bisectors within $t$ is $s(A(t)-1)$. The passage to the limit uses only bounded distances. A competitor within $2r$ has $b\le a+4r$ by the triangle inequality, and for fixed $s$ its mass is bounded uniformly as $\nu$ goes to zero. One may couple on this bounded mass interval. Almost surely there are finitely many sites and no limiting ties or threshold equalities. The probability of missing the first site within $L$ is $e^{-\nu V_n(L)}$. Bounded convergence then removes the conditioning on $s$.

The conditional probability of no bisector within $r$ is $\exp[-s(A(r)-1)]$. For (3) put one point at $t$ and forbid every other point through $2r-t$. Integrating $s A'(t)\exp[-s(A(2r-t)-1)]$ against the first-mass density gives (3). This second exclusion accounts for the square on the denominator.

## 3. Recovering centres close to one interface

On the event in (3) with depth $t$, any candidate defeating $x$ must be in the cell of the unique competitor whose bisector lies at distance $t$. Indeed, the winner's ball of radius $t$ lies in its untruncated cell up to its boundary. It lies on the far side of the bisector with the original site. Hence that bisector lies within $2r-t$ of $x$. These comparisons take place in the common embedded chart, including points of the winner's depth ball. A farther site cannot win. The possible winners are inside $B_{2r}(x)$ and at signed distance at least $t$ beyond the separating hyperplane.

For a point at distance $s$ from $x$, let $\alpha$ be the angle to the perpendicular pointing toward the competitor. The signed hyperbolic sine of its distance beyond the bisector is
$$-\sinh t\cosh s+\cosh t\sinh s\cos\alpha.$$
Requiring it to be at least $\sinh t$ gives
$$\cos\alpha\ge\tanh t/\tanh(s/2)\ge 2t/s,\qquad 2t\le s\le2r,$$
by monotonicity of $\tanh u/u$. In exponential coordinates at $x$ the region is contained in a Euclidean radius-$2r$ cap cut at coordinate $2t$. The Jacobian is at most $(\sinh(2r)/(2r))^h$. Since $V_n(r)$ is at least the Euclidean radius-$r$ volume, the possible winner region has volume at most
$$ V_n(r)\,2^n(\sinh(2r)/(2r))^h H_n(t/r).$$

We record an elementary Blichfeldt-type estimate $\Delta\le B_n(r)$. For centres at polar coordinates $(a_i,u_i)$ about a fixed origin, let $v_i=\sinh(a_i)u_i$. Their Euclidean distances are at least $2\sinh r$, since
$$\|v_i-v_j\|^2=2(\cosh d_{ij}-1)+(\cosh a_i-\cosh a_j)^2.$$
If $m$ of the vectors lie within radius $\sqrt2\sinh r$, summing pairwise distances squared gives
$m\sum_i\|v_i\|^2\ge 2m(m-1)\sinh^2r$ on this subset. Consequently $\sum_i [1-\|v_i\|^2/(2\sinh^2r)]_+\le1$. Take expectations and integrate in $v$ with volume element $dv/\sqrt{1+\|v\|^2}$. The integral of this weight is at least
$$\frac{2\kappa_n(\sqrt2\sinh r)^n}{(n+2)\sqrt{1+2\sinh^2r}},$$
where $\kappa_n$ is the Euclidean unit ball volume. Use $V_n(r)\le\kappa_n\sinh^n r$ to obtain the bound.

Conditional on the sites and the candidates of the original cell, the independent competitor cell contributes at most $\lambda$ times the cap volume in expected defeating candidates. By the union bound, survival at $x$ has conditional probability at least $[1-K_n(r)H_n(t/r)]_+$. This uses no independence inside a sampled packing. Integrate over the candidates in the first cell by its mean intensity, sum over cells and divide by $\operatorname{vol}(M)$. Sections 1 and 2 bound the limiting expected retained intensity below by $\lambda$ times the right side of (2). On each compact manifold the optimal count is at least the expected count. Lifting gives a periodic packing with density equal to the quotient count per volume times $V_n(r)$, with no reduction in radius. Taking the supremum over input laws proves (2).

## 4. Explicit interval in four dimensions

Here $Z$ has density $16z^2\sqrt{1-z^2}/\pi$ on $[0,1]$, so $c=c_4=64/(5\pi)$ and $\mathbb E Z^2=1/2$. In particular $4.074<c<4.075$. For $0\le t\le0.02$,
$$ A'(t)\ge c,\qquad
 A(t)\le 1+c\sinh t+9\sinh^2 t/(1-2\sinh t)\le1+ct+10t^2.$$
The derivative uses $\cosh t/\sqrt{1+Z^2\sinh^2t}\ge1$. For the upper estimate use $\operatorname{arsinh} v\le v$, expand the exponential through its first-order term and bound the terms starting at order two by a geometric series with ratio $2\sinh t$. The last inequality follows from $\sinh t/t\le1+t^2/5$ on this interval.

For $0<r\le0.01$ these imply
$$
 \frac{1-W(r)}r\le\frac{c+10r}{1+cr+10r^2}\le c-6r,\qquad
 A(2r-t)^{-2}\ge1-12r\quad(0.6r\le t\le r).
$$
The second bound follows from $(1+v)^{-2}\ge1-2v$ and $2r-t\le1.4r$. Also $K_4(r)\le12.03$ by the bound on $\sinh t/t$. For $0\le y\le b=2/5$,
$$
 H_4(1-y)=\frac8{3\pi}\int_0^y (2v-v^2)^{3/2}\,dv
 \le\frac{32\sqrt2}{15\pi}\,y^{5/2}(1-y/2).
$$
Here $(1-v/2)^{3/2}\le1-7v/10$ follows by squaring. In (2) keep $t/r=1-y$ only for $0\le y\le b$. The integral is at least $rc(1-12r)$ times
$$
 b-12.03\frac{32\sqrt2}{15\pi}\,b^{7/2}(2/7-b/9)>0.287 .
$$
Thus the relative loss divided by $r$ is at most $4.075-6r-4.074\cdot0.287(1-12r)<3$. This proves (1).

The [rational checks](check.py) use exact fractions and two-sided arctangent series estimates for $\pi$. The separate numerical angular comparisons with the zero-cell formula are diagnostics. Run Python 3 on check.py to reproduce the [results](checks.txt).

## Limitation

For every fixed $r>0$ the guaranteed factor in (2) is strictly below one. Indeed even accepting every centre in the single-interface event still excludes positive probability of two bisectors at distances less than $r$. Taking a larger quotient or sending $\nu$ further down cannot eliminate that loss in this estimate. The proof gives no upper bound below one for the actual ratio and no counterexample to the question.
