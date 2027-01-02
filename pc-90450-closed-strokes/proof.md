# A lower bound from distinct material trajectories for the closed squirmer

Denis Titov · Independent researcher · Partial result for [Physics Commons PC-90450](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90450)

## 1. Result

Use the [statement of Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3579) without changing the stride, pole conditions, or compression budget. Write $d=1/4$, $w(y)=\operatorname{sech}^3 y$, $W(y)=\sum_{j\in\mathbb Z}w(y+jd)$. Define
$$
 q(y)=\sqrt{1-\lambda/W(y)},\qquad
 0<\lambda<\min W,\qquad \int_0^d\frac{2}{q(y)}\,dy=1.
$$
The integral increases continuously from $2d$ to infinity (use a quadratic upper estimate on $W-\min W$ near a minimum). I obtain
$$
 \boxed{\displaystyle
 \liminf_{M\to\infty}(\log M)R(M)>
 L_0:=\frac{3\pi}{4}\left(\lambda+4\int_0^d W(y)q(y)\,dy\right)>18.5055.}
 \tag{1}
$$
This improves the problem note's lower estimate $15.25$. The single-wave benchmark $C$ is about $19.7392$. Section 7 gives a sufficient condition on limiting trajectories for the lower bound $C$, and a necessary mechanism for a strict improvement over that wave. I do not settle the unrestricted equality question.

The main device is to count velocities at distinct limiting positions, including those of single selected paths. A cluster of coincident paths pays only once. Labeling by the time average gives compactness. Weighting afterward by the minimum converts the excursion constraint into a sharp bound on the mass of each cluster.

## 2. Cost and trace estimate

For a sequence of admissible smooth strokes put $H=\log M\to\infty$. Use $y=\log\tan(\theta/2)$, and $v(y,t)=u(\theta,t)/\sin\theta$ so $\dot Y=v(Y,t)$. Put
$$
 \psi=\sqrt{\sin\theta}(u-\sin\theta)=\sqrt{w(y)}(v-1),\qquad
 L=-\partial_\theta^2+\frac{3}{4\sin^2\theta},\qquad
 B=\sqrt L-\tfrac12\Pi .
$$
Here $L$ is Friedrichs and $\Pi$ projects onto $\sin^{3/2}\theta$. I use the spectral normalization and kernel estimate from [Zhang and Cui, Sections 4–6](https://github.com/DelicateNorman/squirmer-return-cost/blob/9924e0eeb76abd38ce4afae04f31e206888a8d26/proof.md). The formulas needed are
$$
 D/U^2-1=\frac34\int_0^1\langle\psi,B\psi\rangle\,dt,\qquad
 |B^{-1}(\theta,\theta')|\le\frac1\pi\log_+\frac1{|\theta-\theta'|}+O(1).
 \tag{2}
$$
Indeed the transformed Legendre velocity modes $\sin^{3/2}\theta P'_n(\cos\theta)(2n+1)/(n(n+1))$ have $L$ eigenvalues $(n+1/2)^2$ and squared norms $2(2n+1)/(n(n+1))$ by the Legendre equation and orthogonality. After removing $\sin^{3/2}\theta$ the polynomials give completeness. Thus the form of $B/3$ has exactly the power weights, and subtracting the steady slip removes $U^2$ after time averaging at $U=2/3$. For the kernel use $B^{-1}=L^{-1/2}+\Pi/3$. The heat integral with weight $s^{-1/2}/\sqrt\pi$ is dominated up to time one by the free heat kernel times this weight (positive potential and Dirichlet killing, by truncation). Integrating gives the indicated coefficient. Large times contribute a bounded term by the spectral gap and the fixed-time bound.

For any probability measure on a fixed compact interior angular interval with density at most $C_0 M H$, its self-pairing under $B^{-1}$ is at most
$$
 H/\pi+O(\log H+1).
 \tag{3}
$$
For each center integrate the bound $\min(1,2C_0 MH e^{-s})$ on ball mass over $s>0$. For two measures separated by a fixed positive distance their mutual pairing is bounded independently of $M$. We will use the elementary dual estimate
$$
 \sum_{i=1}^k |\langle\psi,\nu_i\rangle|^2
 \le \|(\langle\nu_i,B^{-1}\nu_j\rangle)_{ij}\|_{\rm op}
        \langle\psi,B\psi\rangle,
$$
by applying the finite observation operator to $B^{1/2}\psi$.

## 3. A whole limiting family and its cost

Take a subsequence on which $H(D/U^2-1)$ tends to a finite value $E$. For each stroke label a path by its time mean $z=\int_0^1Y\,dt$. This is an increasing smooth coordinate onto the line since all displacements from the initial meridian coordinate are at most $d$. Write $Y_H(z,t)$ for the resulting path. Then
$$
 |Y_H(z,t)-z|\le d,\qquad
 \frac{\partial_z Y_H(z,t)}{\partial_z Y_H(z,s)}
 \in [(e^{2d} M)^{-1},e^{2d}M].
$$
In fact the area element is $\operatorname{sech}^2 y\,dy\,d\varphi$ and $|(\log\operatorname{sech}^2)'|\le 2$. As the mean of the derivative is one, the lower bound on the derivative itself is $(e^{2d}M)^{-1}$.

Fix $z$ in a compact interval. Average the paths over either neighboring interval of labels of length $H^{-1}$. At any time the uniform probability on that interval maps to an angular measure satisfying (3), because $\sin\theta$ stays bounded below on the corresponding compact set. The time derivative of the average minus one is the integral of $\psi/\sqrt w$ against this probability. The kernel argument for (3) still gives $O(H)$ for the weighted measure, since $1/\sqrt w$ is bounded there. Thus the two averages are uniformly bounded in $H^1$ in time. Their ordered difference has time integral exactly $H^{-1}$, so their uniform distance tends to zero by equicontinuity. They sandwich the single path.

Diagonal extraction at rational labels gives continuous periodic limits $Y(z,t)$ with common local $1/2$-Hölder bounds in time. For two ordered labels the time $L^1$ distance equals their difference. Together with those Hölder bounds this gives uniform continuity in the label on compact sets. Extension from rational labels and monotone squeezing on finite rational grids give locally uniform convergence in $(z,t)$, with preserved means, order and excursions. Each fixed path is in $H^1$ by the same averaging argument.

For any finite selection of labels the following holds:
$$
 \frac{4E}{3\pi}\ \ge\
 \int_0^1\sum_{y\ {\rm distinct}} w(y)(1-v_y)^2\,dt,\qquad
 v_y=\partial_tY(z,t)\ \text{at }Y(z,t)=y .
 \tag{4}
$$
For almost every time any two coincident selected paths have equal derivative, since the derivative of an absolutely continuous difference vanishes almost everywhere on its zero set. To prove (4), take right-hand label averages of $\psi$ without the factor $1/\sqrt w$. These converge weakly in time $L^2$ to $\sqrt{w(Y)}(\dot Y-1)$. Indeed their primitive part is the derivative of the packet average of $G(Y_H)$ with $G'=\sqrt w$, and both that average and the subtracted average of $\sqrt w$ converge uniformly. The weak bound is (3).

At each time select the first representative in position order and successively the first subsequent position more than $\delta$ from the last selected one, using the limit family. This gives measurable time sets independent of $H$. The corresponding packets are uniformly separated for large $H$ since their diameters in position tend uniformly to zero by local uniform convergence. The finite Gram matrix has norm at most $H/\pi+O_{\delta,k}(\log H+1)$ by row sums. Integrate, use (2) and weak lower semicontinuity with the fixed time masks, then send $\delta$ to zero using Fatou. This proves (4). Increasing finite sets extend (4) to any fixed countable collection, counting each position once.

## 4. Mass in a moving window and downward coverage

Use all rational mean labels for (4). At each time let the sum be over their distinct positions, using the first rational representative in a fixed enumeration. We next choose weights that need not be discrete.

Write $x(z)=\min_t Y(z,t)$. It is continuous, nondecreasing, onto, with $z-d\le x(z)\le z$. For any constant $0<\lambda<\min W$ let
$$
 \phi(y)=\lambda w(y)/W(y),\qquad
 m(x)=\frac{d}{dx}\sum_{j\ge0}\phi(x-jd).
$$
This is the sliding multiplier of Zhang and Cui, Section 7. The left sum divided by $\lambda$ is the fraction of weight at translates $x-jd$ with $j\ge 0$ among all translates. Its derivative is strictly positive because $(\log w)'$ strictly decreases, so every left term has larger logarithmic derivative than every strictly right term. The limits are zero and one by exponential decay. Telescoping gives
$$
 m>0,\quad \int_{\mathbb R}m=\lambda,\qquad \int_{y-d}^y m(x)\,dx=\phi(y).
$$
Put $d\mu(z)=m(x(z))\,dx(z)$ in the Stieltjes sense. It has no atoms and pushes forward to $m(x)\,dx$. At time $t$ give a position $y$ mass $R_y=\mu\{z:Y(z,t)=y\}$. Then
$$
 0\le R_y\le\phi(y)
$$
because all its minima lie in the window $[y-d,y]$. Any positive-mass fiber is an interval of positive length, hence represented by a rational label. For $dt\,d\mu$ almost every contact with such a representative the velocities agree, by Fubini and the zero-set derivative fact applied to each rational representative. On singleton fibers the velocity equals one for $dt\,d\mu$ almost every such pair: the countable family alone need not sample this diffuse mass, so we give a separate argument.

Sample $k$ labels independently from $\mu/\lambda$ and apply (4) to each fixed realization. At singleton fibers all sampled positions with this property are almost surely distinct. The expected cost contributed by them is $k/\lambda$ times the integral of the corresponding cost over $dt\,d\mu$. Since the bound is independent of $k$, the integral is zero. The sets are measurable by continuity and monotonicity, and time derivatives can be taken as limits of measurable difference quotients. Fibers of positive length but zero mass contribute nothing to this integral by countability at fixed time. Thus when integrating a mass term we may ignore the diffuse part **only if its integrand vanishes at speed one**, or else must keep its value there. We will keep that value explicitly.

Also, writing $v_-=\max(-v,0)$, for nonnegative integrable continuous $b$,
$$
 \int_0^1\sum_y b(y)(v_y)_-\,dt\ \ge\ \int_{\mathbb R} b(y)\,dy .
 \tag{5}
$$
Indeed a level in the interior of a rational trajectory's range has at least one descending passage for almost every such level. This follows from periodicity and the one-dimensional area formula for absolutely continuous functions (images of the exceptional and zero-derivative sets are null). Partition the rational graphs by first representative at each time and apply the formula on those time sets. Contacts with different velocities occur only on null sets with null images. Thus (5) counts distinct descending events, with time taken modulo a period.

For coverage, a level outside all open rational ranges is outside all open ranges by continuity. Approach that level with minima strictly below it. The corresponding means stay bounded and their maxima cannot exceed the level. A convergent subsequence gives a stationary path there. Only finitely many such levels can occur in a compact interval by (4) applied to arbitrary finite selections and positivity of $w$. This proves coverage up to a null set.

## 5. The two-speed inequality

Here a subtle weight correction is useful. Put $s=q(y)$, $b_0=(1-s)/(1+s)$. At a rational position the inequality
$$
 w(1-v)^2\ \ge\ R(1-v)-b_0 Rv+4sw v_-
 \tag{6}
$$
holds for every $0\le R\le\phi=w(1-s^2)$. Both sides are affine in $R$. At zero mass it follows from $(1+|v|)^2\ge4|v|$ for $v<0$. At full mass the remainder is $w(|v|-s)^2$. Equality at zero mass requires $v=1$ and at full mass requires $|v|=s$. No intermediate mass gives equality.

For $v=1$ the mass term is $-b_0 R$. Thus any diffuse mass omitted on the right side can only decrease the bound when restored. More explicitly the sum of the represented mass terms integrated in time equals
$$
 \int d\mu(z)\int_0^1 [1-(1+b_0(Y))\dot Y]\,dt
 \quad+\quad\int_{\text{diffuse}} b_0(Y)\,dt\,d\mu\ \ge\ \lambda .
$$
The derivative term has a primitive in $Y$ and integrates to zero on each path. All integrations are justified first for compactly restricted $\mu$, then by exhaustion. In detail, the integrand $1-(1+b_0)v$ in absolute value is bounded by $1+2|v|$. On represented fibers,
$\int\sum R_y|1-v_y|\,dt$ is finite by Cauchy–Schwarz, (4) and $\sum R_y^2/w(y)\le\sum R_y\le\lambda$. On diffuse fibers $v=1$ almost everywhere. The sum of the nonnegative downward terms is finite as well by (4) and $4v_-\le(1-v)^2$.

Integrating (6) and applying (5) yields
$$
 4E/(3\pi)\ge\lambda+4\int_{\mathbb R} w q .
$$
This expression is maximized by the choice in Section 1, since its derivative in $\lambda$ is $1-2\int_0^d 1/q$. The argument works for arbitrary bounded-cost sequences and hence for approximate infima.

## 6. Why the inequality is strict

If equality held for the optimizing choice, the downward count would be one almost everywhere, by positivity of $wq$. For almost every time, each rational path either has speed one and zero fiber mass, or has absolute speed $q$ and full fiber mass. In particular its velocity is nonzero almost everywhere. Almost every level of its open range is crossed once down and once up: the down count is bounded by the total count, and the two counts agree by periodicity. With $\ell$ its excursion and $x$ its minimum, the one-dimensional area formula gives
$$
 1\ \le\ 2\int_x^{x+\ell}\frac{dy}{q(y)}
 \ \le\ 2\int_x^{x+d}\frac{dy}{q(y)}=1 .
$$
Consequently every rational path has excursion $d$ and absolute speed $q$ almost everywhere, since speed one would give strict loss in the occupation estimate. Almost every time, all rational positions must carry full window mass. Two distinct such positions cannot have separation less than $d$. Their windows would overlap on positive $m$-mass, and the two disjoint fibers would then require more mass than the preimage of the union of the windows contains.

Take rational means $0$ and $d/2$. Their continuous ordered separation lies in $\{0\}\cup[d,\infty)$ almost everywhere, hence everywhere. Continuity makes its time mean $d/2$ impossible. This also excludes a sequence approaching equality, since the compactness argument applies to that sequence. It gives no explicit size for the strict surplus.

For an elementary numerical lower estimate use $\lambda_0=3\pi/2$. By the beta integral for the transform of $\operatorname{sech}$ and $(\operatorname{sech})''=\operatorname{sech}-2w$, the Fourier expansion of $W/(2\pi)$ has constant one and coefficients
$(1+(8\pi j)^2)/\cosh(4\pi^2 j)$ for $j\ne0$, as in Section 8 of the problem note. Their total absolute sum is below $10^{-12}$ (bound each positive-index term by $2(1+640j^2)e^{-39j}$ and double). So $q_0>0.49999999999$ and the value at $\lambda_0$ exceeds $18.5055$ after multiplying by $3\pi/4$. The optimum is at most $15\pi^2/8$ by concavity of $W\mapsto\sqrt{W(W-\lambda)}$ and optimization for constant $W=2\pi$.

## 7. A narrower obstruction to beating the benchmark

Choose instead $\lambda_*$ so $s(y)=\sqrt{1-\lambda_*/W(y)}$ has $\int_0^d 1/s=3d$. Thus $p_*=1/s$ is exactly the scalar optimizer from Section 7 of the problem note: the derivative of $W(p+2+1/p)$ at $p_*$ is the constant $\lambda_*$. With this multiplier an alternative to (6) is
$$
 w(1-v)^2 \ge R(1-v)+w(1+s)^2v_- -
 \big[R(1-v)-w(1-v)^2\big]_+\,{\bf1}_{0<v<1}.
 \tag{7}
$$
For negative $v$ the worst mass is full, yielding the square $w(|v|-s)^2$. The diffuse term now vanishes. The unpenalized lower estimate after integration is exactly $C$ since
$$
 \lambda_*+\int_0^d W(1+s)^2
 =\int_0^d W(1/s+2+s).
$$
Indeed $W(1-s^2)=\lambda_*$, so the difference of the two integrands, in the order right minus left, is $\lambda_*(1/s+1)$. Here $\int_0^d 1/s=3d=3/4$ and $\int_0^d(1/s+1)=4d=1$. Therefore
$$
 E\ge C-\frac{3\pi}{4}\int_0^1\sum_{y:\ 0<v_y<1}
       [R_y(1-v_y)-w(y)(1-v_y)^2]_+\,dt .
$$
In particular a limit below $C$ requires a positive integrated contribution from **forward** clusters with
$$
 s(y)^2<v_y<1,\qquad R_y>w(y)(1-v_y).
$$
This is a necessary condition, with the limiting family and the minimum weights defined above. It applies even if there is no description by a single traveling wave. A sequence without these clusters cannot beat the proposed benchmark. Eliminating their possible net advantage for general paths is open here.

## 8. A matching lower bound allowing slow forward clusters

Here is a further conditional result where the penalty in (7) can actually be removed. Use the family of Section 3 and the weights of Section 7. Assume

1. For almost every height $y$ there is one distinct descending event in the countable family in (4), with inverse speed $p(y)=1/|v_-(y)|\ge 2$ (here the speed refers to that event).
2. For $\mu$-almost every path, the set of times with zero velocity has measure zero.

Then $E\ge C$, **without any lower bound on positive speeds**. In particular a proof of optimality in this class need not assume that distinct forward paths stay separated. I do not know that general low-cost limits satisfy these two assumptions.

For clarity, $p$ is the actual inverse downward speed, potentially nonperiodic. It is locally integrable, by (4), the area formula and $w>0$ on compacts. The rational events can be listed measurably, for example by the one-dimensional area formula on injective pieces. For $\mu$-almost all paths the descending times agree almost everywhere in height on their ranges with that unique event. Indeed a negative velocity cannot occur on the diffuse part by Section 4, or on a zero-mass interval fiber on a set of positive product measure. Velocities on the remaining fibers agree with the representative almost everywhere. Projecting the exceptional times by an absolutely continuous path preserves nullity. The count of descending events per path is therefore one at almost every height of its open range. This gives total negative variation equal to its excursion, so the path is monotone from a maximum down to a minimum and monotone on the remaining arc. The second assumption rules out flats and singular occupation. The inverse times on both arcs are absolutely continuous, by the area formula with reciprocal speed (the zero-speed set costs no time).

The mass can now be parametrized by minima $x$ with measure $m(x)\,dx$. A continuous nondecreasing minimum map has only countably many values with nontrivial interval preimage. For a typical path with upper endpoint $X_x$, at a level $x<y<X_x$ let $b_x(y)$ be its time below $y$, measured from descent to ascent. Then
$$
 b_x(x)=0,\quad b_x(X_x)=1,\qquad b'_x(y)=p(y)+1/v_x(y),
$$
where $v_x(y)>0$ denotes its ascent speed. Put
$$
 D_x(y)=b_x(y)-\int_x^y(1+p(\xi))\,d\xi,\qquad
 h(b)=\frac1{1-k(1-b)},\quad k=0.95 .
$$
Integrating the derivative of $h(b_x)(D_x)_+$ from minimum to maximum gives
$$
 \int_{\rm ascent}(1-v)\,dt=D_x(X_x)\le
 \int_{\rm ascent}
 \left[h(b_x){\bf1}_{D_x>0}(1-v)
       -k h(b_x)^2(D_x)_+(1+p(y)v)\right]\,dt .
 \tag{8.1}
$$
All quantities here are evaluated on the rising arc. The inequality uses $h(1)=1$, $h'=-kh^2$, and $D_x(x)=0$. The integrations against $m(x)\,dx$ are finite: the variation on the rise is at most $d$, $0\le(D_x)_+\le1$, and $\int_{\rm ascent}(1+pv)dt=1$.

Consider one upward group at a time and level, of common velocity $v>0$. For almost every such encounter in product measure the descending instant at this level was common to its paths, hence $b_x=b$ is common too. To see the null-set issue explicitly, the exceptional heights of the unique-event assertion pull back to null times on each good rising arc by absolute continuity of its inverse. The same applies to path-specific exceptions for the descending instant. Fubini then gives the assertion for almost every time on the positive-mass groups. The elapsed time is taken modulo one between the two crossings. Endpoints have zero time. The diffuse part has $v=1$ and contributes at most zero to (8.1).

In the group restrict to $D_x>0$, with resulting mass $S$ and first moment $J=\int_{D_x>0}D_x m(x)\,dx$ over that group. For two such minima $x_1<x_2$ the difference in $D_x$ is exactly $\int_{x_1}^{x_2}(1+p)$, at least $3(x_2-x_1)$. We will verify $m(x)\le5.6 w(y)$ in the whole window $y-d\le x\le y$. Thus the mass with $0<D_x\le u$ is at most $5.6 w(y)u/3$, which by integration gives
$$
 J\ge\frac{3S^2}{2\cdot 5.6 w(y)},\qquad
 h S(1-v)-k h^2 J(1+p(y)v)
 \le w(y)(1-v)^2 .
$$
The second bound is completion of the square, using $k\cdot 3/(2\cdot 5.6)>1/4$. This pays for the whole integrated forward mass term with the distinct forward energy. For a descending group (7) holds with no penalty. Summing over groups and using closure as in Section 7 now gives $E\ge C$.

**Window estimate.** The coefficient bound of Section 6 and the same geometric sum with an extra $8\pi j$ give $|W'/W|<10^{-9}$ and $|W/(2\pi)-1|<10^{-12}$. Since $1/s$ has mean three, $\lambda_*/W$ equals $8/9$ somewhere and is everywhere below $0.89$. For $x\le0$ differentiate the left sum for $m$ in Section 4. For $z\le0$,
$$
 0\le w'(z)\le\frac{3}{1-e^{-3d}}\int_{z-d}^z w'(t)\,dt
$$
by $w'=3|\tanh z|w$ on that side and $w(t)\ge w(z)e^{-3|t-z|}$. Summing gives the same factor times $w(x)$. Also $\sum_{j\ge0}w(x-jd)\le 8w(x)/(1-e^{-3d})$ by the exponential bounds for $\operatorname{sech}$. For $x>0$ differentiate the complementary sum over $x+jd$, $j\ge1$, with a minus sign. By reflection the two bounds then use $w(x+d)$. For $x\le0$, $w(x)/w(y)\le\cosh^3 d$ throughout the window, and for $x>0$, $w(x+d)\le w(y)$. Thus
$$
 \frac{m(x)}{w(y)}
 \le 0.89\,\cosh^3(d)\frac{3+8\cdot10^{-9}}{1-e^{-3d}}<5.6 .
$$

The conditional proof isolates what can defeat this comparison: multiple descending events, fast descent beyond its density estimate, or positive time at zero speed. It provides no example with an advantage.
