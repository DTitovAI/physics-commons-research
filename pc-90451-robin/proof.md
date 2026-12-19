# Two uniform fixed-perimeter comparisons for the second exterior Robin level

Denis Titov (independent researcher) with OpenAI Codex

## Result and scope

Use the smooth planar obstacles and the outward normal of the exterior in [PC-90451](https://github.com/OpenRSI-Foundation/physics-commons/issues/3583). Put $R=P_{\rm bdry}/(2\pi)$ and $\beta=-\alpha R>1$.

**Theorem.** In each of the following two regimes, the disk of the same perimeter strictly maximizes the second level, up to rigid motions.

1. The obstacle is convex and $\beta$ exceeds an absolute constant. There is no bound on the curvature from above.
2. After rescaling by $1/R$ and translation the boundary is a sufficiently small $C^2$ radial deformation of the unit circle. The size allowed is independent of $\beta>1$.

The constants are existential. This leaves the general nonconvex problem and intermediate or weak attraction for general convex shapes open. In particular, this is a partial result on Conjecture 1.2(b) of [Krejcirik and Lotoreichik](https://arxiv.org/abs/2307.14286). The phase below is the parallel-curve phase from their [equal-area comparison](https://arxiv.org/abs/2610.34320), with an arbitrary constant rotation. Here the disk is fixed by perimeter. We change the amplitude and control the mixed term by an index argument. The second result also uses a different test, correcting only one side of the angular spectrum. See the [problem note](https://github.com/hmyuuu/OP/tree/ba47daf2c5d6b4db4598e77ec53181f3f98f98ef/research/OP-0004-exterior-robin-eigenvalue) for context and the threshold test.

Rescale to $R=1$. Write $\langle\cdot\rangle$ for mean over a period of length $2\pi$, and normalize periodic $L^2$ norms accordingly. Define $x>0$ by
$$
 F(r)=K_1(xr)/K_1(x),\qquad \beta=-F'(1)=1+xK_0(x)/K_1(x).
$$
Here $K_j$ are modified Bessel functions of the second kind. This parametrizes the disk second level $-x^2$ by separation of variables as in the cited papers. Indeed the modes $\pm1$ give this level, the radial mode lies below by removal of the angular energy, higher modes cost more, and each radial channel has negative index at most one by setting its trace to zero. The quantity $\beta$ increases from 1 to infinity, also by the radial Dirichlet principle at fixed trace. It suffices to exhibit two negative directions, negative definite on their span, for the form
$$
 Q(u)=\frac1{2\pi}\left[\int_E(|\nabla u|^2+x^2|u|^2)-\beta\int_{\partial E}|u|^2\right].
$$
Polarization is linear in the first argument. All tests for each $x>0$ are in the form domain.

## 1. A one-dimensional consequence of index at most one

Write the positive unit tangent of the convex boundary as $\exp(i(s+\psi(s)))$ in arclength $s$ after a rotation. Choose the periodic lift with $\langle\psi\rangle=0$. Set
$$
 \eta=\psi'=\kappa-1\ge-1,\qquad D=\langle\psi^2\rangle .
$$
Here $\kappa$ is curvature. Closure and the quadratic remainder bound for the complex exponential give
$$
 |\langle e^{is}\psi\rangle|\le D/2,\qquad
 \langle\kappa\psi^2\rangle=D. \tag{1}
$$
The second identity follows by integrating $(\psi^3)'$.

**Lemma.** Along any sequence $L\to\infty$ of such data, if the periodic form
$$
 \int(|f'|^2+L\eta |f|^2)\,ds
$$
has negative index at most one, then $LD\to0$.

*Proof.* Let $\ell$ be the infimum of lengths of proper open arcs admitting a negative compactly supported test, with default $2\pi$. Dirichlet Poincare and $\eta\ge-1$ give $\ell\ge\pi/\sqrt L$ for large $L$. Every shorter arc is stable, meaning its first Dirichlet eigenvalue is nonnegative. When $\ell<1/10$, take a negative arc $I$ of length less than $2\ell$. Its open complement (outside its closure) is stable by disjoint supports.

Use a smooth real partition $\sum\chi_j^2=1$ with each support compact in a stable arc and
$$
 \int\sum|\chi_j'|^2\le C/\ell .
$$
For $\ell\ge1/10$ take a fixed fine cover. Otherwise take one cutoff supported outside $\overline I$, equal to 1 at distance at least $\ell/2$ and vanishing within $\ell/4$. Cover the region within $\ell/2$ of $I$ by a bounded number of bumps supported in arcs of length $3\ell/4$, each equal to 1 on its middle third. Use derivatives bounded by $C/\ell$ and divide all cutoffs by their pointwise Euclidean norm. All derivatives are then supported within distance $2\ell$ of $I$.

On each stable interval let $p_j$ be the logarithmic derivative of its positive first Dirichlet eigenfunction, with eigenvalue $\lambda_j\ge0$. Products below extend by zero off the interval when cut off. Since $L\eta=p_j'+p_j^2+\lambda_j$, summing gives
$$
 L\eta=P_0'+\mu,\quad P_0=\sum\chi_j^2p_j,\quad
 \mu=\sum[(\chi_jp_j-\chi_j')^2+\lambda_j\chi_j^2]-\sum|\chi_j'|^2 .
$$
As $\int\mu=0$, we have $\|\mu\|_{\rm TV}\le C/\ell$ and $\int |P_0|^2\le C/\ell$ by Cauchy and completion of the square. In particular $P_0/\sqrt L\to0$ in $L^2$ and $\mu/\sqrt L$ is bounded in total variation. Taking the periodic mean-zero primitive of $L\psi'=P_0'+\mu$ gives $D=O(1/L)$.

Every weak measure limit of $\mu/\sqrt L$ has zero mass and zero first harmonic, the latter by (1) and $P_0/\sqrt L\to0$. If $\ell$ stays bounded below, the limit is zero. Otherwise pass to a subsequence with $\ell\to0$ and $I$ shrinking to a point $s_0$. The limit is nonnegative away from $s_0$ by the support of the derivatives. Testing with $1-\cos(s-s_0)$ forces it to be supported at $s_0$, hence zero. This exhausts the subsequences. Mean-zero primitives converge strongly to zero in $L^2$ by dominated convergence of Fourier squares, using a constant times $1/n^2$ as majorant. Thus $\sqrt L\,\psi\to0$ in $L^2$. $\square$

## 2. Uniform comparison at strong attraction

Assume failure of strict comparison along noncircles with $x\to\infty$. Convexity gives global exterior normal coordinates $(s,t)$, $t\ge0$, with scale factor $w=1+t\kappa$. Write $P=1+t$, $g(t)=F(P)$, $d=-g'/g$. Integration by parts, the radial equation and $g'(0)=-\beta$ give
$$
 Q(gU)=\int_0^\infty g^2\left\langle
 w|U_t|^2+\frac{|U_s|^2}{w}
 +\left(\frac{d\eta}{P}-\frac{w}{P^2}\right)|U|^2\right\rangle dt. \tag{2}
$$
In fact $w_t-w/P=\eta/P$. The integral representation of $K_1$ and the derivative recurrence imply $x\le d\le x+1/P$. Hence
$$
 \int g^2\sim\int g^2/P\sim 1/(2x),\qquad
 \int g^2 d/P\to1/2.
$$
All omitted radial limits are 0 and infinity. For $U=f(s)$ use $1/w\le1$ and drop the negative term. The result is bounded above by the form of the lemma (with mean in place of integral) times $\int g^2$, for $L=\int g^2d/P\,/\,\int g^2\sim x$. This periodic form must have index at most one, since otherwise (2) would already prove strict comparison. Consequently $xD\to0$, with $D>0$.

Take $H'=\psi$, $\langle H\rangle=0$, $f=1+H$ and
$$
 U_0=1,\qquad U_1=e^{i\chi}f,\qquad
 \chi=s+t\psi/P .
$$
Then $\|H\|_\infty=O(\sqrt D)$, $\chi_s=w/P$, $\chi_t=\psi/P^2$, and $\langle w e^{i\chi}\rangle=0$. The first diagonal entry is $-\int g^2/P\sim-1/(2x)$. The angular phase cost cancels exactly in the second, leaving
$$
 Q(gU_1)=\int g^2\left[
 \frac{\langle w f^2\psi^2\rangle}{P^4}+
 \left\langle\frac{\psi^2}w\right\rangle
 -\frac{2d}P\langle\psi^2 f\rangle\right]dt
 \le -(1-o(1))D .
$$
Indeed $\langle\eta f^2\rangle=-2\langle\psi^2 f\rangle$, $\langle w\psi^2\rangle=PD$ by (1), and the integrated positive terms cost $O(D/x)$.

For the mixed entry, $\langle w e^{i\chi}f\rangle=O(P\sqrt D)$ and
$$
 \langle\eta e^{i\chi} f\rangle=
 -\langle e^{i\chi}\psi^2\rangle-i\langle \psi (w/P)e^{i\chi} f\rangle=O(D).
$$
In the last mean replacing $f$ by 1 costs $O(D)$ by weighted Cauchy, and replacing $\chi$ by $s$ costs $O(D)$ by $|\chi-s|\le|\psi|$. Now $w/P=1+(t/P)\eta$ and $\langle\psi\eta e^{is}\rangle=-i\langle\psi^2 e^{is}\rangle/2$, so (1) applies. The mixed entry of (2) is therefore $O(D+\sqrt D/x)$, with square $o(D/x)$. The matrix is negative definite, a contradiction. This proves the first assertion without a shape-dependent onset.

## 3. Local comparison, uniformly down to the threshold

Fix any finite $K\ge2$ and take $0<x\le K$. Write the boundary radius as $r_0=1+h(\theta)$, with $\delta=\|h\|_{C^2}$ small. Translate the origin so $h_{\pm1}=0$, using $h_n=\langle h e^{-in\theta}\rangle$. This costs at most a constant factor in smallness. Indeed the radial intersection with the translated rays stays transverse, and the derivative of the first cosine and sine coefficients at the disk under a center shift is minus the identity in real amplitudes. The finite-dimensional implicit function theorem with the graph as parameter applies (only first derivatives of the radial intersection are needed for those two integrals).

Put $M=\|h\|_2$. We will use
$$
 \langle h\rangle=-\tfrac12\|h'\|_2^2+O(\delta M^2),\qquad
 |\langle h\rangle|\le C\delta M,\quad \|h'^2\|_2\le3\delta M. \tag{3}
$$
Indeed $\langle\sqrt{r_0^2+h'^2}\rangle=1$ and the expansion costs $O(\langle |h|h'^2+h'^4\rangle)$. Integration by parts with $h|h|/2$ bounds the first mean by $\delta M^2/2$, and $\langle h'^4\rangle=-3\langle h h'^2 h''\rangle$ gives the last estimate. Also $\|h'\|_2^2\le\delta M$. These estimates retain the $M^2$ scale even at very high frequencies.

Write
$$
 a=\beta^2-\beta-1-x^2,\qquad \gamma=\beta+a,\qquad
 b=(1/2-\beta)a+\beta/2+1 .
$$
The bounds used below are
$$
 -1\le a\le-1/2,\quad \gamma\ge\beta-1,\quad
 b\le 2+\tfrac32(\beta-1). \tag{4}
$$
In fact $x\beta'=\gamma$ by the Bessel equation, so $xa'=\beta+2+(2\beta+1)a$. At the two barriers the derivatives point strictly outwards as $x$ increases. For large $x$, $\beta=x+1/2+3/(8x)-3/(8x^2)+O(x^{-3})$, so $a=-1/2-3/(4x)+O(x^{-2})$ and backward propagation proves (4). For instance this expansion follows by setting $y=x(\cosh v-1)$ in $K_1(x)=\int_0^\infty e^{-x\cosh v}\cosh v\,dv$. After extracting $e^{-x}/\sqrt{2x}$ the integrand is $e^{-y}y^{-1/2}(1+y/x)(1+y/(2x))^{-1/2}$. Expanding through degree two in $y/x$ gives relative coefficients $3/8,-15/128$, with Taylor remainders integrable also under $x\partial_x$ by exponential decay.

We need two more elementary estimates. For $x\ge2$, $\beta-1\ge x-1/2$ follows by $\cosh v-1\le\sinh^2 v/2$ and integration by parts in the same representation. For $x\le2$, $\beta-1\ge x^2/4$ since $K_0(x)/(xK_1(x))$ is decreasing (differentiate using $(xK_1)'=-xK_0$, $K_0'=-K_1$ and $K_1>K_0$), and the estimate at 2 suffices.

Use $u_0=F(r)$ and $u=F(r)e^{i\theta}$. Derivatives of $F$ near radius one to any fixed order are uniformly bounded with constants depending only on $K$, by the radial ODE and bounded initial data. The exact boundary flux gives
$$
 Q(u)=\langle-r_0 F F'-\beta F^2\sqrt{r_0^2+h'^2}\rangle
 =bM^2-\tfrac12\gamma\|h'\|_2^2+O_K(\delta M^2), \tag{5}
$$
with boundary evaluations on the left. Indeed the coefficients of $h,h^2$ in $r_0F^2(-F'/F-\beta)$ are $a,b$ by the ODE, and the arclength term supplies $-\beta h'^2/2$ before (3). Subtracting $\langle\int_{r_0}^\infty F^2\,dr/r\rangle$ gives $Q(u_0)\le-c_K<0$, using just a fixed short radial interval near 1. For any test $v$ the mixed entry is
$$
 Q(u,v)=\langle e^{i\theta}(a h+i h'+e)\overline{v(r_0,\theta)}\rangle,\quad
 \|e\|_2\le C_K\delta M . \tag{6}
$$
Here the boundary expression before expansion is $-r_0F'+i h'F/r_0-\beta F\sqrt{r_0^2+h'^2}$. The remainder follows from (3). Thus $Q(u,u_0)=O_K(\delta M)$ by centering.

For $x\ge2$ set $v=0$. In (5) the combined coefficient of $|h_n|^2$ for the pair $\pm n$, $n\ge3$, is at most $4-(n^2-3)(\beta-1)$, strictly negative with magnitude bounded below by a fixed multiple of $n$.

For $x<2$ set instead
$$
 X=\log(r/r_0),\qquad
 v=\tau\sum_{n\ge3}h_n e^{i(n+1)\theta}e^{-(n+1)X},\qquad \tau=7/6 .
$$
Put $N=\sum_{n\ge3} n|h_n|^2\le M\|h'\|_2\le\delta M$. In the flat half-cylinder $X>0$ the radial and angular Dirichlet terms together cost $n+1$ per squared amplitude, the mass term $x^2/(2n)$ and the boundary term $-\beta$. On the actual graph replace $\partial_\theta$ by $\partial_\theta-(h'/r_0)\partial_X$, multiply the mass density $e^{2X}$ by $r_0^2$, and the trace density by $\sqrt{r_0^2+h'^2}$. These changes cost $O(\delta N)$. Consequently
$$
 Q(v)\le \tau^2\sum_{n\ge3}n|h_n|^2+O(\delta N),\quad
 Q(u,v)=\tau\sum_{n\ge3}(a-n)|h_n|^2+O_K(\delta M^2)
$$
by $\beta-1\ge x^2/4$ and (6). Also $Q(v,u_0)=O_K(\delta M)$. To see this, integrate the $u_0$ equation by parts. Its boundary factor $-r_0 F'-\beta F\sqrt{r_0^2+h'^2}$ is $O_K(\delta)$, and its volume residual is $-F/r^2$. After changing to $X$, replace $F(r_0 e^X)$ by $F(e^X)$, which integrates to zero against $v$ in angle. This costs $O_K(\delta M)$ because $\sup_{r\ge1/2}|r F'(r)|\le C_K$ and $\|v(X,\cdot)\|_2\le C M e^{-4X}$. The derivative bound follows from the recurrence and monotonicity of $r F(r)$.

For $x<2$, the combined coefficient for $n\ge3$ in $Q(u+v)$ is thus bounded above, before remainders, by
$$
 2b-\gamma n^2+2\tau(a-n)+\tau^2 n
 \le 4-7/6-35n/36\le -n/36.
$$
This is the role of the one-sided correction. For both ranges, with $U=u+v$, (3) now gives for small $\delta$
$$
 Q(U)\le C_K |h_2|^2-c N+C_K\delta M^2,\qquad
 |Q(U,u_0)|\le C_K\delta M. \tag{7}
$$
If $|h_2|\le c'_K M$ for a sufficiently small fixed $c'_K>0$, Parseval and (3) imply $N\gtrsim M^2$. Thus the span with $u_0$ is negative definite when $M>0$.

Otherwise use the split of the two circular modes. By (6)
$$
 Q(U,\bar U)=(a+2)h_{-2}+O_K(\delta M).
$$
Indeed $F(r_0)=1+O_K(\delta)$ with $L^2$ difference $O_K(M)$, the trace of $v$ has norm $O(M)$, and $\|h'\|_\infty\le\delta$. The term $Q(v,\bar v)$ is $O_K(N)$ by the absolute energy bounds above. Since $a+2\ge1$, choose a phase so that $\sqrt2\,{\rm Re}(e^{i\phi}U)$ has form $Q(U)-|Q(U,\bar U)|$. This is at most $-c'_K M/2$ for small $\delta$ by (7), with mixed entry still $O_K(\delta M)$. Again the span with $u_0$ works.

Finally a small $C^2$ neighborhood consists of convex shapes. Take $K$ above the onset in Section 2 and use this local argument below $K$. The only excluded graph with $M=0$ is the disk. This proves the second assertion.

