# Five alternating signs of consecutive magnitude association at fixed positive coupling

## 1. Result

In the stationary temporal ETAS model of PC-90990, **yes**. The three requested signs can occur strictly inside a five-cut pattern. All parameters, including the coupling, are held fixed while the cutoff changes.

Let $0<n,q,\theta,p<1$ be **arbitrary fixed** numbers. The problem uses $p=1/5$. On the entire real time axis take Poisson immigration at rate $\mu$ with density $f(x)=e^{-x}$ for $x\ge0$. Each event of mark $x$ independently produces Poisson direct children at positive lags $t$ with intensity

$$
 k(x)g(t) f(y)[1+\theta h(x)v(y)]\,dt\,dy,
\qquad
 k(x)=n\epsilon e^{(1-\epsilon)x},\quad g(t)=q(1+t)^{-1-q},
$$
$$
 h(x)=1-2e^{-\epsilon x},\qquad v(y)=1-2e^{-y}.
$$

Keep marks at least $d$, without altering the genealogy. Under the law of a typical retained event **by count**, let $X_0,X_1$ be its mark and that of the next retained event across all families. Write $C(d)=\Pr_d(X_0,X_1\ge d-\log p)-p^2$, with the inequality required for both.

**Theorem.** Set $b=1/2+n/16$, $a=-\log b$, $\mu=\exp(a/\epsilon)$. For every sufficiently small $\epsilon>0$, at the five increasing finite cuts $d=-\log(\eta)/\epsilon$ in the order

$$
 \eta=1,\qquad 7/10+n/40,\qquad 1/2+n/10,\qquad 1/2+n/32,\qquad 2/5
$$

the signs of $C$ are respectively $+,-,+,-,+$. In particular the middle three answer the question for a single admissible vector. The quantifier on $\epsilon$ is pointwise in the fixed parameters. We do not give a numerical cutoff for how small it must be. These are population signs, with no truncation of marks in the model.

**Relation to prior results.** Zhang and Cui [2] derived the parent-score and time/event identities, proved a $+,-,+$ example and eventual positivity for fixed parameters, and posed the three-cut question. Qingyun Qian [3] already gave a positive answer by a small-coupling argument, first taking a derivative at $\theta=0$ and then using the small-$\epsilon$ regime. With [2] this yields four signs starting with a negative one. We use the exponential immigration scale of [3] and prove fixed-positive-coupling asymptotics. They give two negative intervals **between** positive observations, for any prescribed $\theta\in(0,1)$, with all five cuts specified. In particular the sign at zero here is positive. Exchanging the two limiting procedures without proof would miss this contribution.

## 2. Palm laws and the two contributions

Use $r=e^{-d}$, $c=rp(1-p)$, $A(x)={\bf1}_{x\ge d-\log p}-p$ and
$W(s)=s/(1+\theta(1-r)s)$. A passing event means a retained one. Its parent score is $h$ of its immediate parent, or zero for an immigrant. All scores after applying $W$ are bounded by $(1-\theta)^{-1}$. Constants below may depend on the fixed parameters.

We have $\int kf=n$, $\int kfh=0$, $\int fv=0$. Each generation from immigration has density $f$ and rate $\mu n^j$ at generation $j$. The sum $\bar\lambda=\mu/(1-n)$ is finite at each parameter choice. The cluster construction gives local finiteness and no ties. There are passing immigrants infinitely often in both directions. By intensity counting, the typical passing event has mark density $f_d=f/r$ on $[d,\infty)$ and intensity $\bar\lambda r$. The next passing event has the same marginal by the one-to-one successor map (in a long window only the two ends can differ).

Write $\mathbb E$ for ordinary stationary time, $\mathbb E^0$ for an event by count without a cutoff, $\mathbb E_d$ for a passing event by count. Conditioning on the parent and passage of the next event, its expected centered indicator is $\theta c W(s)$. Indeed $\int_d^\infty f A=0$, $\int_d^\infty f A v=r c$, and the passing probability is $r[1+\theta(1-r)s]$. The decision that it is the first pass uses no further information on its mark. Thus, as in [2],

$$
 F:=\frac{C(d)}{\theta c}=\mathbb E_d[A(X_0)W(s_1)] . \tag{1}
$$

Let $T,s_o$ be the first passing time and parent score in the future with the selected event's descendants removed. Let $U,s_u$ be their counterparts among those descendants alone, with $U=\infty$ if absent. The old future includes births from all families and subsequent hidden events. At time zero just before the selected event write

$$
 \Lambda=\mu+\sum_{t_i<0} k(x_i)g(-t_i),\quad
 S=\sum_{t_i<0} k(x_i)h(x_i)g(-t_i),\quad z=S/\Lambda.
$$

The conditional mark intensity is $f(x)[\Lambda+\theta S v(x)]$. Thus the uncut event law weights the ordinary past by $\Lambda/\bar\lambda$ and then samples density $f(1+\theta z v)$. Conditional on that past, the old future is independent of the selected mark by the independent increments of the Poisson clouds. The uncut event passes with unconditional probability $r$. Integrating $A$ against its mark density over passing marks gives the exact decomposition

$$
 F=\underbrace{\theta c\,\mathbb E^0[z W(s_o)]}_{I}
 +\underbrace{\mathbb E_d[A(X_0){\bf1}_{U<T}\{W(s_u)-W(s_o)\}]}_{R}. \tag{2}
$$

The first term is inherited from the past. The second changes the score only when a descendant arrives first. A score on an absent event can be assigned zero.

**Descendant bounds.** Put $G(t)=\int_0^t g(v)\,dv$. From a fixed mark $x$, the expected number of generation $j\ge1$ passes with lag in a set $B$ is bounded by

$$
 2r k(x)n^{j-1}\int_B g^{*j}(t)\,dt . \tag{3}
$$

Dominate the first transition by $2f$, then use preservation of $f$ up to factor $n$ at each further generation. Delays are independent of the marks. Summing gives a bound $K r k(x)$ over all times, with an extra factor $G(t)$ up to time $t$, or $G(t)^2$ for generations at least two up to $t$. On any interval of length $t$ an extra factor $qt$ works since $\|g^{*j}\|_\infty\le q$. After time $t$ a factor $\delta(t)\to0$ works by summability of $n^{j-1}$ and the tails of each convolution. This requires no finite mean delay.

## 3. Genealogy under event sampling

We describe a second realization of the retained law. Given $X_0=x\ge d$, its generation $J$ has probabilities $(1-n)n^j$. Its ancestor delays are independent with law $g$. From a child with mark $w$ the preceding ancestor has rescaled mark $y=\epsilon x_{\rm parent}$ with density

$$
 e^{-y}\{1+\theta h_y v(w)\},\qquad h_y=1-2e^{-y}. \tag{4}
$$

The remaining process consists of an independent stationary background, independent ordinary side branches at each ancestor, and the descendants of the selected event. To see this, count paths of length $j$ from an immigrant to the selected event. Their intensity is the immigration intensity times the successive offspring intensities. At each Poisson step, summing over the distinguished point leaves the remaining cloud with its original law, by the Poisson counting identity. Integrating from the immigrant down gives endpoint rate $\mu n^j f(x)$, and dividing successive joint densities by the endpoint marginals gives (4). This also justifies (3) for side branches at any ancestor, with their times measured from that ancestor.

Take $d=\alpha/\epsilon$, $\eta=e^{-\alpha}$ and $L=\mu r$. For $\alpha>0$ the rescaled ancestors converge in total variation to independent marks of density $e^{-y}(1+\theta h_y)$ conditional on $J$, uniformly for $x\ge d$. For a fixed length this follows by dominated convergence in (4), since $v(x)\to1$ uniformly and $v(y/\epsilon)\to1$ for $y>0$. Truncate the geometric tail for arbitrary lengths. Throughout, limit statements given the selected mark may therefore be integrated by fixing a finite list of rescaled ancestors and delays outside null boundaries. We spell out the needed domination below.

For $u>0$ put
$$
 H(u)=n\int_0^u e^{-y}h_y\,dy=-n e^{-u}(1-e^{-u}),\quad
 \ell(u)=n(1-e^{-u})+\theta H(u),\quad D(u)=1-\ell(u).
$$
Here $0<\ell(u)<n$. Write $H_*=H(a),\ D_*=D(a)$. Let $B_u$ denote that all rescaled ancestors lie below $u$, including the empty path. The limits are
$$
 \Pr_d(B_u)\longrightarrow P_u=\frac{1-n}{D(u)},\qquad
 \mathbb E_d[{\bf1}_{B_u} W(s_0)]\longrightarrow P_u H(u), \tag{5}
$$
where $s_0$ is the parent score of the selected event. Sum the geometric series for the first identity. For the second, the first parent factor $1+\theta h_y$ cancels the limiting denominator of $W$, the empty path contributes zero, and later ancestors give the same geometric series.

## 4. Ordinary-time intensity at exponential immigration rate

We need a probability limit, not a replacement of the intensity by its mean. Under the ordinary stationary law,
$$
 V=\frac{\Lambda+\theta S}{\mu}\ \longrightarrow\ \frac1{D_*},\qquad
 S/\mu\ \longrightarrow\ H_*/D_*,\qquad
 \Lambda/\mu\ \longrightarrow\ (1-\theta H_*)/D_* . \tag{6}
$$

Here and below a time convolution acts on the past, e.g. $g*V(t)=\int_0^\infty g(s)V(t-s)\,ds$. For $\psi=1+\theta h$ or $h$, consider the shot sum with weight $k\psi$ and kernel $g$, divided by $\mu$. First restrict the source marks to at most
$m_\epsilon=\log\mu+\frac12\log(1/\epsilon)$. The difference between this restricted sum and its predictable compensator has second moment at most

$$
 \frac{4\bar\lambda}{\mu^2}\|g\|_2^2\int_0^{m_\epsilon} k^2 f
 \ \le\ K\epsilon^2 e^{m_\epsilon}/\mu=O(\epsilon^{3/2}).
$$

Indeed the centered counting integral has orthogonal martingale increments, with mean quadratic variation given by the mean integral of its squared weights against the conditional intensity. One can first integrate over a finite past and pass in $L^2$. The same estimate holds with any fixed $g^{*j}$, $j\ge1$, which is also a bounded probability density. In the restricted compensator replace $v$ by 1 at $L^1$ cost $O(\int k f(1-v))=O(\epsilon)$, using $|S|\le\Lambda$ and $\mathbb E\Lambda=\bar\lambda$. The result is $(\int_0^{m_\epsilon} k\psi f)\,g*V$.

The omitted **actual** high sources contribute $o_{\Pr}(1)$, including after any fixed number of further convolutions. In the last $M$ time units their occurrence probability is bounded by $M\bar\lambda e^{-m_\epsilon}=O(M\sqrt\epsilon)$. The older normalized sum has absolute first moment at most $K\int_M^\infty g^{*j}$ for the respective kernel, uniformly in $\epsilon$. Let $M$ grow after taking the small-$\epsilon$ limit. This argument makes no small-mean assertion for the whole omitted sum.

Taking the first weight, we have
$$
 V=1+\ell_\epsilon\,g*V+e_\epsilon,\qquad
 \ell_\epsilon=\ell(\epsilon m_\epsilon)\to\ell(a)<1,
$$
where $e_\epsilon$ and each fixed further convolution converge to zero in probability. This follows by the same estimates on the convolved shot sums, using Fubini by absolute first moments. Iterating any fixed $j$ times, the remainder $\ell_\epsilon^j g^{*j}*V$ has $L^1$ norm at most $K n^j$. Letting $j$ increase gives the first limit, and the identical argument starting at $g*V$ gives its limit too. The second weight has coefficient $H(\epsilon m_\epsilon)$ multiplying $g*V$. Subtraction proves the last limit of (6).

## 5. Frequent passes, $0\le\alpha<a$

Here $L\to\infty$. We first show that
$$
 \liminf_{\epsilon\to0}\mathbb E^0[z W(s_o)]>0 . \tag{7}
$$
Given the uncut past, consider only immigrants and direct children of pre-zero events. Call these primary arrivals. Write $\Lambda_t,S_t$ for their two sums, including immigration in $\Lambda_t$, using kernels $g(t-t_i)$ and only $t_i<0$. The primary passing rate at $t$ is
$r[\Lambda_t+\theta(1-r)S_t]$, and its $W$-weighted rate is $r S_t$. Each nonnegative source rate relative to its initial value lies in $[(1+t)^{-1-q},1]$. Hence up to $t=K_0/(r\Lambda)$ the mean score conditional on an arrival time differs from $z/[1+\theta(1-r)z]$ by $o(1)$ uniformly in the past for fixed $K_0$, since $r\Lambda\ge L$. The probability of no primary pass by then is at most $\exp(-(1-\theta)K_0(1+t)^{-1-q})$. Passes from post-zero parents in the old future have conditional expected count up to $t$ at most $K r\Lambda t^2$. To see this, primary births have mark intensity at most $2\Lambda f$ and their descendants satisfy (3). The bound vanishes at the specified time. Take $K_0$ large after $\epsilon\to0$. We obtain
$$
 \mathbb E^0[z W(s_o)]=\mathbb E^0\frac{z^2}{1+\theta(1-r)z}+o(1).
$$
The right side has positive lower limit since the uncut law weights the ordinary past by $\Lambda/\bar\lambda\ge1-n$, and (6) gives $z\to H_* /(1-\theta H_*)\ne0$ at ordinary time. This proves (7), including $d=0$.

At all cutoffs $T$ is bounded by the first future passing immigrant in the independent background, so $LT$ has tails bounded by $e^{-t}$ at $t\ge0$, also given the selected mark and genealogy. By (3), $|R|\le K\mathbb E_d[r k(X_0)]/L=K n\eta/L$. Since $rL=\exp((a-2\alpha)/\epsilon)$, (2) and (7) prove **positivity for every fixed $0\le\alpha<a/2$**. For $a/2<\alpha<a$, $LI\to0$ and we need the coefficient of $R$.

### 5.1. Waiting-time moments in the old future

For $0<\alpha<a$ let $T_b,s_b$ be the first pass and parent score of an independent ordinary background after time zero. For every bounded interval of scaled times $t=w/L$, (6) and the kernel ratio above give convergence in probability of the scaled primary rate and its weighted version to $1/D_*$ and $H_*/D_*$, uniformly on that interval. The primary arrivals given the past form a Poisson process. Multiplying the rates by survival $\exp(-\int_0^t r[\Lambda_v+\theta(1-r)S_v]\,dv)$ gives the first-arrival law and its weighted version. The resulting integrals on bounded intervals against bounded tests are bounded by the score bound times the test bound, hence converge in expectation. Other passes have probability $O(1/L)$ there by the preceding estimate averaged over ordinary time. Thus $LT_b$ converges to an exponential variable of mean $D_*$, and weighting by $W(s_b)$ multiplies this limiting law by $H_*$. Passing immigrants give uniform integrability including for the first moments.

Return to the selected event. Given a fixed finite path on $B_a$, the probability of any pass from the other branches of its ancestors in $[0,K_0/L]$ is at most $K K_0\sum_i k(x_i)/\mu=o(1)$ by the interval bound in (3). This includes branches born before zero. On the complement, some $y_i>a$ almost surely off the boundary. Its direct passing children alone have diverging expected count on this interval, for each $K_0>0$, since $k(x_i)/\mu\to\infty$ and the kernel is positive at the fixed age. Hence $LT\to0$ there. Using (4), (5) and the exponential envelope gives, uniformly in $x\ge d$,
$$
 \mathbb E_d[LT\mid X_0=x]\ \to\ P_a D_*=1-n,\qquad
 \mathbb E_d[LT W(s_o)\mid X_0=x]\ \to\ (1-n)H_* . \tag{8}
$$

### 5.2. Replacement by a direct child

Write $\beta(x)=r k(x)$ and $d_x=1+\theta(1-r)h(x)$. Conditional on $X_0=x$ the descendant tree is independent of the old future. Removing passes of generation two or higher from the competition changes $R$ by $O(\mathbb E_d[\beta(X_0)]/L^2)$ by (3) and the second moment bound on $LT$. For direct children the chance of winning by $T$ is $1-\exp[-\beta(x)d_xG(T)]$ and their parent score is $h(x)$.

In $LR$, integrate using $y=\epsilon x$, so $f_d(x)\beta(x)\,dx=n e^{-y}\,dy$. The conditional factor multiplying $A(x)$ and this measure is
$$
 \mathbb E_d\left[
 \frac L{\beta(x)}(1-e^{-\beta(x)d_xG(T)})
 \{W(h(x))-W(s_o)\}\mid X_0=x\right] .
$$
It is uniformly bounded by $K\mathbb E_d[LT\mid X_0=x]$. For fixed $y>a$ it tends to zero by $L/\beta(x)=\mu/k(x)\to0$. For $\alpha<y<a$, $\beta(x)/L\to0$. Linearize the exponential using $0\le v-1+e^{-v}\le v^2/2$ for $v\ge0$ and use $G(t)=qt+O(t^2)$, with errors tending to zero by the scaled second moment bound. Since $d_x W(h(x))=h_y$, (8) gives limit $q(1-n)[h_y-(1+\theta h_y)H_*]$. Also $A(y/\epsilon)\to1-p$ for $y>\alpha$. Thus for $a/2<\alpha<a$,
$$
 \lim_{\epsilon\to0} LF=
 qn(1-n)(1-p)(\eta-b)
 \left[(1-\theta H_*)(1-\eta-b)-H_*\right]. \tag{9}
$$
Here the mean of $h_y$ with weight $e^{-y}$ from $\alpha$ to $a$ is $1-\eta-b$.

## 6. Rare passes, $\alpha>a$

Now $L\to0$. We need the distribution of the score at the first background pass after an ordinary time, not the score at a typical pass.

### 6.1. Length weighting and ancestors

Let $G_-$ be the previous passing gap under the retained event law. For a bounded function $\phi$, stationarity gives
$$
 \mathbb E[\phi(s_b)]=\bar\lambda r\,\mathbb E_d[G_-\,\phi(s_0)]. \tag{10}
$$
Indeed each passing point receives all times in the gap immediately before it. Integrate the assigned score over a unit interval and exchange the time integral with the intensity integral over receiving points. This proves (10) including the case $\phi=1$.

The independent background of the Palm construction has backward passing gap $T_b^-$ from zero. Always $G_-\le T_b^-$ and $LT_b^-$ has the same exponential tail bound as $LT_b$ by passing immigrants. On $B_\alpha$, all ancestors are hidden, and with a fixed rescaled path the expected number of passing events in all their side branches is at most $K\sum_i r k(x_i)\to0$. Thus $G_-=T_b^-$ with probability tending to one. Outside $B_\alpha$ a passing ancestor lies at finite age on a fixed path, so $LG_-\to0$. By domination, for $\phi=1,W$,
$$
 \mathbb E_d[LG_-\,\phi(s_0)]
 =\mathbb E[LT_b^-]\,\mathbb E_d[{\bf1}_{B_\alpha}\phi(s_0)]+o(1).
$$
For example, one may truncate $LT_b^-$ at a fixed level, apply bounded convergence on the path law, then remove the truncation. The left side for $\phi=1$ equals $1-n$. Dividing and using (5) proves
$$
 \mathbb E[W(s_b)]\ \to\ H(\alpha). \tag{11}
$$

For the old future, on $B_\alpha$ the same side-branch bound gives $(T,s_o)=(T_b,s_b)$ with probability tending to one. Also $T_b\to\infty$ in probability since the expected background count in any interval of length $t$ is $Lt/(1-n)$. On $B_\alpha^c$, a fixed ancestor with $y_i>\alpha$ has $r k(x_i)\to\infty$, so its direct passing children force $T\to0$ in probability. As in Section 3 these conclusions after integrating the paths are uniform conditional on any $x\ge d$.

### 6.2. First passing descendants

Stop each descendant line of an event of mark $x$ at its first pass. Denote the expected total number of stopped points by $N(x)$ and the expected sum of their $W$-scores by $M(x)$. The first pass anywhere in the tree is among these points. By (3) both expectations in absolute value are bounded by $K\beta(x)$. Each of $J_0=N/\beta$ and $J_0=M/\beta$ solves
$$
 J_0(x)=j(x)+\int_0^d k(t)f(t)[1+\theta h(x)v(t)] J_0(t)\,dt, \tag{12}
$$
with $j(x)=d_x$ and $j(x)=h(x)$ respectively. The second direct term again uses the cancellation with $W$. Let $\mathcal K$ denote the integral operator in (12). For $j\ge1$,
$\|\mathcal K^j\|_{\infty\to\infty}\le 2n^j$. Indeed enlarge the hidden domain to all marks, bound the first tilt by 2 and integrate successively using $\int kfh=0$. Thus the bounded solution is unique and the inverse of $1-\mathcal K$ is positive, of norm at most $(1+n)/(1-n)$.

Put $H=H(\alpha)$ and $H_v=\int_0^d kfhv$. The cancellation has an **exact finite-$\epsilon$ identity**:
$$
 \frac{M-HN}{\beta}=h+\theta[H_v-(1-r)H]\frac{M}{\beta}. \tag{13}
$$
Indeed $(1-\mathcal K)h=h-H-\theta h H_v$. Applying $1-\mathcal K$ to either side of (13) gives $h-Hd_x$. The correction coefficient is $O(\epsilon+r)$ because $\int k f(1-v)=2n\epsilon/(1+\epsilon)$ and $|H|\le n$. Thus the left side converges uniformly to $h$ in the sense of a vanishing sup norm difference.

We also need a bound on multiple hits. Write $P(x)=\Pr_x(U<\infty)$, $\Delta=N-P\ge0$. The count of direct children producing at least one stopped point, including the child itself if passing, is Poisson of mean $m(x)\le N(x)$ by independent thinning. Thus $P(x)=1-e^{-m(x)}$ and
$$
 \Delta(x)\le N(x)^2/2+
 k(x)\int_0^d f(t)[1+\theta h(x)v(t)]\Delta(t)\,dt .
$$
The ratio $\Delta/\beta$ is bounded by (3), and $\beta(t)\le n\epsilon$ on hidden marks. Divide by $\beta$ on hidden marks. Iterating the resulting inequality with the positive inverse above gives $\sup_{x<d}\Delta(x)/\beta(x)=O(\epsilon)$. Substitution in the unrestricted inequality yields
$$
 \Delta(x)\le K(\beta(x)^2+\epsilon\beta(x)). \tag{14}
$$
Replacing the sum of scores by the first score costs at most $\|W\|_\infty\Delta$ in absolute expectation, since every other stopped point is extra. This estimate avoids taking a second moment of the unrestricted productivity.

### 6.3. Cancellation of the hidden-line contribution

Let $R_x$ denote the conditional mean of the indicator times score difference in (2), without $A$, given $X_0=x$. On $B_\alpha^c$ its contribution is $o(\beta(x))$ uniformly by the bound $K\beta(x)G(T)$ and the small waiting time. On $B_\alpha$ one can remove the time restriction on tree hits at cost $o(\beta(x))$ by (3) with $\delta(T)$ and $T\to\infty$. Replacing the old score by the background score costs $o(\beta(x))$ too, by conditional independence of this tree and the old future and the bound on $N$. Consequently (5), (11), (13), (14) give
$$
 \begin{aligned}
 R_x&=P_\alpha[M(x)-H N(x)]+o(\beta(x))+O(\beta(x)^2+\epsilon\beta(x))\\
    &=P_\alpha\beta(x)h(x)+o(\beta(x))+O(\beta(x)^2+\epsilon\beta(x)).
 \end{aligned} \tag{15}
$$
The small relative errors are uniform in the selected mark. The cancellation uses the length-weighted score in (11).

Set $x=d+u$. Under event sampling $u$ has density $e^{-u}$ and $\beta(x)=n\epsilon\eta e^{(1-\epsilon)u}$. Use (15) only up to $u_0=\log(1/\epsilon)$. Beyond this, the actual bounded score difference contributes $O(\epsilon)$ by the exponential law. Below $u_0$, the integral of $\beta^2$ against that law is $O(\epsilon^2 e^{u_0})=O(\epsilon)$, $h(x)=1-2\eta+o(1)$ uniformly, and
$$
 \int_0^{u_0} e^{-u}A(d+u)\beta(d+u)\,du
 \sim n\eta(1-p)\epsilon\log(1/\epsilon).
$$
Indeed $e^{-\epsilon u}\to1$ uniformly there and only a bounded initial segment has $A\ne1-p$. Since $|I|=O(r)$ is exponentially small,
$$
 \lim_{\epsilon\to0}\frac{F}{\epsilon\log(1/\epsilon)}
 =P_\alpha n\eta(1-p)(1-2\eta). \tag{16}
$$

## 7. Strict signs and scope

At zero use (7) and the bound on $R$. Write $J_*=-H_*=n b(1-b)$. In the window $b<\eta<\sqrt b$ the sign in (9) is that of
$$
 \frac{J_*}{1+\theta J_*}-(\eta+b-1),\qquad
 \frac{63}{320}n\le \frac{J_*}{1+\theta J_*}\le\frac n4 .
$$
The bounds follow from $b(1-b)=1/4-n^2/256$ and $1+\theta J_*\le5/4$. Both proposed dense cuts belong to that window. Indeed $1/2+n/10>b$, $7/10+n/40$ exceeds $1/2+n/10$, and $(7/10+n/40)^2<b$. At the lower of these two cutoffs, with $\eta=7/10+n/40$, the subtracted value is $1/5+7n/80>n/4$. At $1/2+n/10$ it is $13n/80<63n/320$. Thus the signs are negative then positive. The remaining two values are below $b$ on opposite sides of $1/2$, so (16) gives negative then positive. All normalizations are strictly positive. Taking the minimum of the five small-$\epsilon$ thresholds proves simultaneity.

For fixed parameters $C$ is continuous at finite cuts. In the uncut event law divide by the passing probability $r$ and use a passing immigrant beyond a slightly higher cut as a finite upper time bound. Almost surely there are only finitely many intervening events and no equality to either specified mark threshold at a fixed cut. Dominated convergence applies. Hence there are at least four sign changes, with no assertion of exact count. This is an existence regime of the stated temporal model, with no inference about any observed catalog.

## References

1. [PC-90990](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90990), [original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8903).
2. Xinglang Zhang and Zhiqing Cui, [When the next large earthquake is less likely](https://github.com/DelicateNorman/quake-ranks/blob/b78aa072ea80df5c4104776f1cd75bc50edfd899/proof.md), especially the parent-score and time/event identities and Theorems A and B.
3. Qingyun Qian, [submission 9589](https://github.com/OpenRSI-Foundation/physics-commons/issues/9589), [Two Separate Ranges of Negative Magnitude Clustering in Stationary Temporal ETAS](https://github.com/QingyunQian/OpenProblemHunter/blob/5ad9ec0ec5e6886d7a762b9b1fd127531efe57d7/problems/PC-90990-etas-magnitude-clustering/proof.md).
4. I. Spassiani and G. Sebastiani, [A new magnitude-dependent ETAS model for earthquakes](https://arxiv.org/abs/1504.05868). The precise parametrization here is that of [1,2].
