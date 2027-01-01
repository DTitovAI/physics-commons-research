# Free planar crystals for the Lennard–Jones–Gauss interaction

Denis Titov · [PC-6135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6135) · [Computer-assisted lemma](shifted.md) · [Scope and checks](physical-audit.md)

## 1. Result and physical case

Consider identical particles anywhere in the plane. Use unordered pairs and denote the triangular lattice of spacing one by $\Lambda$. For any fixed pair law $V$ put
$$
 E_V(X)=\sum_{i<j} V(|x_i-x_j|),\qquad
 e_V(d)=\frac12\sum_{z\in\Lambda}' V(d|z|),\qquad
 \Delta_{V,d}(X)=E_V(X)-N e_V(d).
$$
The prime excludes the origin. No hypothesis about the density, regularity or shape of the competitor $X$ is imposed. Points are distinct.

**Physical case.** For the untruncated Lennard–Jones–Gauss law
$$
 V(r)=r^{-12}-2r^{-6}-\epsilon e^{-25(r-R)^2},\qquad
 1.11\le R\le1.15,\qquad 0<\epsilon\le0.1,                          \tag{20}
$$
every sequence of exact free minimizers with $N\to\infty$ has a subsequence converging locally about particle centers to a rotated triangular lattice of a unique spacing $d$. Coordinates in this conclusion are the original coordinates after translations. At $\epsilon=0.1$ the spacing lies in $(0.995,0.996)$ throughout the interval of $R$. The corresponding spacing of the unmodified interaction is in $(0.9901,0.9902)$.

Equation (20) uses the potential in [Engel and Trebin, eq. (1) and pp. 1–2](https://arxiv.org/pdf/0705.0213) with $\sigma^2=0.02$, also studied in [their later phase diagram, eq. (1)](https://arxiv.org/pdf/0807.0875). Their sampling grid includes depth $0.1$ and centers $1.11,1.12,1.13,1.14,1.15$. Their annealing runs used periodic boundaries and a cutoff at $2.5$. Here we prove a ground-state result for their analytic pair formula in free space with all distances retained. We make no assertion about finite-time cooling, the entire phase diagram, or calibration to a particular material.

**General form.** Let $\mu$ be any positive finite Borel measure of mass $m$ on $[1.11,1.15]$, $0<m\le1/10$. Choose $0\le c\le1/10$, $0\le a\le1-10m$. Use any smooth function $w$ on the positive axis satisfying
$$
 w(y)=0\ (y\ge25/16),\qquad |w|\le 1/40,\quad |w'|\le1/12,\quad w''\ge-1 .
$$
Take
$$
 V(r)=r^{-12}-2r^{-6}-cr^{-3}
       -\int e^{-25(r-R)^2}\,d\mu(R)+a\,w(r^2).                     \tag{21}
$$
All these inequalities are tests on the input. No pressure is prescribed. Taking $a=c=0$, $\mu=\epsilon\delta_R$ gives (20).

**Theorem.** The interaction (21) is smooth for $r>0$, has a divergent repulsive core and one attractive well, tends to zero from below, is stable and has minimizers at every finite $N$. There is a unique minimizing triangular spacing $.98<d<1$. Write $Z_j=\sum' |z|^{-j}$, $\beta=2d^{-6}$ and
$$
 M(r)=\frac{\beta Z_6}{2Z_{12}}r^{-12}-\beta r^{-6}.
$$
With $W_R$ specified below, and $\Delta_{W_R,1}$ denoting the excess for the radial law $r\mapsto W_R(r^2)$, we have
$$
 \Delta_{V,d}(X)
 \ge \gamma\Delta_{M,1}(X/d)+3\int\Delta_{W_R,1}(X/d)\,d\mu(R)
 \ge 0,\quad
 \gamma=
 \begin{cases}1/8 & a=0,\\ 1/20 & a>0.\end{cases}                 \tag{22}
$$
The minimum energy is $Ne_V(d)+o(N)$. For every sequence of configurations of excess $o(N)$, all but $o(N)$ of the centers pass each fixed local weak neighborhood test for the orbit of $d\Lambda$ under rotations. Hence the particle-centered assertion of (20) holds for the entire class (21). The full translation group of the limiting counting measure is the rotated lattice itself, of rank two. Positive changes of length and energy units are immaterial.

## 2. Radial shape and the stationary scale

Derivatives with respect to $r$ may be taken under the integral by compactness of the parameter range. Put $q=1.05$. On $0<r\le q$ one has
$$
 r^{14}V''(r)\ge156-84q^6-1.2q^9-(5+1/6+4q^2)q^{14}>0 .
$$
Indeed the shifted part contributes at worst $-50m$ by $(1-2x)e^{-x}\ge-1$ for $x\ge0$, and the local second derivative is $2w'(r^2)+4r^2w''(r^2)$. On $[q,5/4]$ the 12–6 derivative is $12(r^{-7}-r^{-13})>1$ by the two endpoints and its single interior maximum. The absolute contributions of the local term and the shifted part together are below $2(5/4)/12+1/2<1$, since $\sup |t|e^{-25t^2}=1/\sqrt{50\mathrm e}$. The inverse cube has a nonnegative derivative and after $5/4$ every term has nonnegative derivative with the 12–6 derivative positive. The derivative starts negative, which proves the single-well assertion. The core and the tail follow directly.

Use squared distance $s$ in units of a trial spacing $d\in[.98,1]$. With $n=|z|^2$ including multiplicities, define
$$
 F_R(s)=-\frac13 e^{-25(d\sqrt{s}-R)^2},\qquad
 p_R=\frac16\sum_z' n F_R'(n).
$$
Here and below $p_R$ depends on $d$. The first derivative is $-25d(d\sqrt s-R)F_R(s)/\sqrt s$. The term at one is negative. After the first shell all terms are positive. The [bounds in the lemma](shifted.md) give $-.72<p_R<0$, and the post-first-shell sum divided by six is below $1/40$. The scaled derivative is exactly
$$
 d e'_V(d)=6d^{-12}(Z_6d^6-Z_{12})+
 \tfrac32 c Z_3 d^{-3} +18\int p_R\,d\mu(R)+6a d^2 w'(d^2).          \tag{23}
$$
Only the first shell meets the support of $w$. All differentiated sums converge locally uniformly here. At $.98$ the first term plus $.15 Z_3d^{-3}+d^2/2$ is negative. At $1$ the lower bound $6(Z_6-Z_{12})-1.8\cdot .72-1/2$ is positive. Use $Z_3<13$ from [the direct theorem, §2](robust.md) and the [rational checks](independent.py). Choose a zero in between.

At $m=.1$, $a=c=0$, at $d=.995$ the magnitude of the first-shell contribution to $p_R$ is at least
$$
 (25/3)d\min_{x=.115,.155} x e^{-25x^2}
$$
by unimodality. Adding $1/40$ to the upper bound for that negative term still makes (23) negative. At $.996$ the bound $p_R>-.72$ suffices for positive sign. These two tests and the pure-law bracket are enclosed by a square truncation of $Z_6,Z_{12}$ in [independent.py](independent.py). On index rings of sup norm $k$ there are $8k$ points with $n\ge3k^2/4$. After ring 40 the omitted $Z_{2j}$ is bounded by $8(4/3)^j40^{2-2j}/(2j-2)$.

## 3. Common scale for all the interactions

For the chosen zero put
$$
 Q_t=\frac16\sum_z' n e^{-t(n-1)},\qquad
 \psi_t(s)=\frac{e^{-t(s-1)}}{tQ_t},\qquad
 W_R=4\psi_8+(p_R-4)\psi_4+F_R,\qquad
 B_R=p_R s^{-6}/Z_{12}-4\psi_8+(4-p_R)\psi_4 .
$$
Each of $W_R,B_R$ has zero scaled derivative sum $\sum' n(\cdot)'(n)$. The [new contact lemma](shifted.md) proves $\Delta_{W_R,1}\ge0$. For the local change put $\lambda=\beta/12$, $g(s)=w(d^2s)/\lambda$, $b=g'(1)$ and use
$$
 J=8\psi_8+(b-8)\psi_4+g,\qquad
 D=b s^{-6}/Z_{12}-8\psi_8+(8-b)\psi_4 .
$$
This $g$ satisfies the [local lemma](window.md) as in [equation (17)](robust.md), and $\Delta_{J,1}\ge0$. An explicit identity in the squared-distance variable is
$$
 V(d\sqrt s)=M(\sqrt s)+C(s)+a\lambda(J+D)
                       +3\int(W_R+B_R)\,d\mu(R),                      \tag{24}
$$
where $C(s)=c d^{-3}[(Z_3/(4 Z_{12}))s^{-6}-s^{-3/2}]$. All lower-order terms agree by cancellation. The coefficients of $s^{-6}$ agree by (23), since the derivative sum for that unit power is $-6Z_{12}$. The excess of $C$ is nonnegative by the pressure comparison for a stationary 12–3 law, with zero allowed. Indeed the two Laplace densities cross once in increasing order, so their negative cumulative pressure is nonnegative before and after the crossing. Apply [the Gaussian excess identity (5)](proof.md). This same argument gives $\Delta_{M,1}\ge0$.

For explicit accounting let $K$ denote the cumulative negative pressure in the Laplace measure of the indicated term. We use the prior monotonicity of the pressure-normalized Gaussian excess, as credited in [§2 of the comparison](proof.md). The analytic estimates of [§4 of the direct theorem](robust.md) give
$$
 K_M\ge18\beta D_0,\quad
 D_0(u)=e^{-u}(u^4/24+u^5/120+u^6/720),\qquad
 K_{M+\lambda D}\ge K_M/20 .
$$
For each $R$ the exact change is
$$
 K_{B_R}(u)=-24\,{\bf1}_{[4,8)}(u)+6p_R\big({\bf1}_{[4,\infty)}(u)-L_6(u)\big)
$$
where $L_6$ is the cumulative pressure fraction for $s^{-6}$. Below 4 this is nonnegative. Between 4 and 8, $D_0>.27$ by both endpoints and its interior maximum. The loss in $K_{M+.3 B_R}$ is at most $.3(24+6\cdot.72)=8.496$, less than $(7/8)36\cdot.27$. From 8 on use $1-L_6\le2D_0$ and the loss is at most $.3\cdot12\cdot.72 D_0$. Thus $K_{M+.3B_R}\ge K_M/8$ everywhere. Use the identity
$$
 M+a\lambda D+3\int B_R\,d\mu =
 (1-a-10m)M+a(M+\lambda D)+10\int(M+.3 B_R)\,d\mu
$$
in the common squared-distance convention. All three weights are nonnegative, with total one. Applying (5) to each term after subtracting its retained fraction of $M$ proves (22). The proof uses neither additivity of optimal spacings nor a separate equilibrium hypothesis on the components.

## 4. From the energy bound to all minimizing sequences

Equation (22) implies linear stability. A minimizing sequence at fixed finite $N$ is separated from collisions, since the pair potential is bounded below and diverges at zero. After a subsequence every pair distance has a limit, finite or infinite. Equivalence classes of finite limiting distance have limiting finite shapes after separate translations and further extraction. If there is more than one class, place these shapes at large finite separations where all cross energies are strictly negative. This strictly beats the limiting energy. Thus there is a minimizer, also trivially at $N=1$.

Take large patches at a fixed spacing $l>0$ in (22). Absolute lattice summability and convergence of the frequency of every fixed offset to one give
$$
 e_V(l)-e_V(d)\ge\gamma(e_M(l/d)-e_M(1)).
$$
One can take index squares with side $\lfloor\sqrt{N}\rfloor$ and complete to exactly $N$ sites by at most two more rows. The right side is positive for $l\ne d$ by direct minimization of the two powers. This proves uniqueness of the minimizing spacing. The same construction at $d$ proves the minimum energy asymptotic. The local defect theorem for $M$ used in [§4 of the comparison](proof.md) now implies local order.

Here is a second route to the geometry that uses the actual shifted interaction. It dispenses with the pure-power defect theorem in this step. The argument adapts [the field method in #12139, §4](https://github.com/DTitovAI/physics-commons-research/blob/9a2e46f41a9481d1f8f8376e7424acf1e149ef06/pc-6135-morse/proof.md). It still uses the prior Gaussian comparison in (22).

Suppose a positive fraction of sites violates a fixed local weak neighborhood of the orbit along some subsequence. Restrict to those configurations. By (22) one can pass to a further subsequence with
$\sum_k\int \Delta_{W_R,1}(X_k/d) / N_k\,d\mu(R)<\infty$.
The integrands are continuous and nonnegative. Since $m>0$, fix one $R$ with $\Delta_{W_R,1}(X_k/d)=o(N_k)$. Set $W=W_R$. Use the [certificate](shifted.md), with $\rho=\sqrt3/2$, points $x_i=X_i/(d\sqrt\rho)$ and field
$$
 H(x)=\sum_i\Phi(\rho|x-x_i|^2).
$$
For the rest of the proof $X_i$ denotes one particle in a configuration. Equation (25) and Plancherel give
$$
 \sum_{i\ne j}(W-\Phi)(\rho|x_i-x_j|^2)=o(N),
 \qquad \int_{\mathbb R^2}|H|^2=o(N).
$$
For the second assertion bound the square of the nonnegative Fourier transform of $\Phi(\rho|\cdot|^2)$ by its supremum times itself.

Choose centers among the violating sites, at least $\eta N$ in number for some $\eta>0$. Discard those with another site at squared argument at most $1/2$. The certificate gives a strictly positive minimum of $W-\Phi$ on $[0,1/2]$, so this discards $o(N)$ sites. The remaining possible centers are uniformly separated. Keep every original particle in the configurations and in the field.

For fixed radius $L\ge1$ the balls around the remaining centers overlap at most $C L^2$ times by disjoint disks. The sum of the counts in those balls is at most $CL^2 N$. For all dyadic $L$ impose counts at most $C_\eta L^4$, excluding in total at most $\eta N/4$ further centers by Markov's inequality and summing the geometric series. For fixed $L$ the sum over centers of both the local squared field integral and the internal pair slack in their balls is $o(N)$ by the same overlap bound. For each integer $j$ impose both errors below $1/j$ in the ball of radius $j$ once the number failing is below $\eta N/4$. Letting $j$ grow by diagonal selection gives centers with vanishing errors on every fixed ball and the simultaneous count bounds.

Translate these centers to zero. Local count bounds imply subsequential vague compactness of the counting measures, for example by extracting the finite lists on increasing balls and testing strictly inside. No two limiting sites can collide, by the zero limit of the internal slack. The limit $Y$ is a simple locally finite set containing zero. Every nonzero squared argument between sites belongs to the contact set $\mathcal N$ from [the lemma](shifted.md). The count bound and Schwartz decay imply uniform convergence of the translated fields on compact sets, by first cutting off distant sites and then using equicontinuity on each compact set. Thus $H_Y$ vanishes identically.

At any site of $Y$, in units with squared argument equal to squared distance, the other sites give a sum of $W$ exactly $-\Phi(0)=\sum_z' W(n)$. We have $W(1)<-.49$ and $W(n)<0$ at all larger contact indices. Indeed $Q_4<1.01$, $h\le1/2$ and $k\le-1/Q_4$ in the lemma. At $n\ge3$,
$$
 |W(n)|\le3 e^{-4(n-1)}+\tfrac13 e^{-2.4n}.
$$
At most $(2\sqrt n+1)^2\le9n$ sites can have squared distance $n$ since all separations are at least one. The sum of these upper bounds with multiplicities $9n$ over all integers $n\ge3$ is below $.05$ by [the rational checks](independent.py). Five or fewer unit neighbors therefore cannot give a sum as negative as $6W(1)$. At least six are required at **every** site. Angular separation at least $\pi/3$ forces exactly six, equally spaced. Propagating along shared edges fills a triangular lattice, and its covering radius $1/\sqrt3$ precludes extra points.

Returning to the original coordinates gives a rotated $d\Lambda$, contradicting the fixed neighborhood failure. The same selection started among all sites produces the required subsequence directly. Translations are at actual particles. All changes of units used in the proof are fixed independently of $N$. The limit has mass one at zero and is locally finite. Any period sends zero to a site, and every lattice vector preserves the measure. This proves the full-period assertion.
