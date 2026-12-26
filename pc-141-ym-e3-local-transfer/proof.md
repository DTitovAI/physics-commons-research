# Resolving a finite Wilson transfer gap and testing a connected vacuum signal with periodic data

**Denis Titov · Independent researcher**  
**PC-141 · YM-E3 · Partial result**

## 1. Results and scope

Use a finite periodic spatial rectangle with $V=L_1L_2$, both sides at least two, in three-dimensional pure defining $SU(2)$ Wilson theory. Use probability Haar measure, one factor
$\exp[-\beta(1-\operatorname{Tr}U_p/2)]$ per square, $\beta\ge1$. Thus $\beta=2b$ in the convention $\exp(b\operatorname{ReTr}U_p)$, up to a common action shift. Write $Z(j)$ for the partition function at time period $j$ on this section. Use the same convention at all periods. All finite-data formulas concern exact integrals or certified enclosures. They count temporal extent and types of readings, with no claim of efficient integration or good conditioning.

Let $P$ be the raw physical one-step transfer, $\lambda_0>\lambda_1\ge\cdots$ its eigenvalues in decreasing order with multiplicity, and
$g=\log(\lambda_0/\lambda_1)$ the **full** lattice gap. Section 3 proves the Wilson bounds used here.

**Theorem 1.** Set $K=23V+3\log\beta$ and $k\ge1$ an integer. Ordinary unmarked $Z(j)$ at **even** periods through $4k+4$ give an explicit interval for $g$ of width at most
$$
 \frac{2(K+\log 8)^2+(2K+18000+\log 8)^2}{8k^2}. \tag{1}
$$
There is a usually much smaller data-dependent width in Section 2. The bound has no purity threshold, no upper limit on excited multiplicities and no unknown spectral parameter. For an additive tolerance $\epsilon$ in $g/a$, the maximum period suffices at order $(V+\log\beta+1)/\sqrt{a\epsilon}$ for $a\epsilon\le1$. This uses a sequence of periods. Section 4 gives an exact obstruction for general positive transfers at the same inverse-square scale in a specified rank regime.

**Theorem 2.** A centered vacuum pair at separated times, or a signed combination of such pairs of the same parity, admits the following two procedures.

* After a positive finite-section lower gap is certified, one marked pair on two copies and a polynomial in the exterior evolution give exponentially small error in the exterior degree times the square root of that lower gap. The constants use the mark bound and $K$. The vacuum mean and the true top eigenvalue are unnecessary.
* Even without a lower gap input, repetitions of a signed block enclose the same quantity from both sides. On each section the enclosure can reach any positive tolerance. For bounded normalized marks, Section 6 characterizes precisely when a **fixed** small source can certify a strict positive margin along a sequence, including cases of vanishing thermal vacuum probability.

The measurements in the second theorem include insertions. Unmarked traces alone contain no matrix elements. Section 7 gives a specific fixed positive energy window test, a scalar lower-edge criterion and the implications for a matched reconstructed hierarchy. No positive limiting lower gap, nonzero limiting scalar or construction of that hierarchy is claimed here.

**Theorem 3 (Section 3.3).** For every spatial polynomial state supported on at most $p$ links of fixed degree, its one-step centered correlation is at least a positive fraction of its variance, uniformly in $\beta\ge1$, volume, location of the links and coefficients. This is an unconditional Wilson result. For the single spatial plaquette it yields $\beta^2 B(j)\ge2^{-44}\rho^j$ for an absolute $0<\rho<1$ at every integer lag in the ground state. This controls survival for a fixed number of steps. At a fixed physical separation the displayed lower bound goes to zero.

## 2. A trace endpoint test and the first two levels

For any nonzero compact self-adjoint Hilbert-Schmidt operator $X$ let $m_j(X)=\operatorname{Tr}X^j$ for even $j\ge2$. Put $L=\|X\|$ and take any upper bound $R$ on $m_2/L^2$. One available choice is
$$
 R=m_2^2/m_4
$$
since $m_4\le L^2 m_2$. Write $C_k$ for the Chebyshev polynomial of the first kind, $C_k(\cos t)=\cos(kt)$. Define
$$
 A_X(s)=\frac{\operatorname{Tr}\{X^2 C_k(X/s)^2\}}{m_2},\qquad
 H(R)=\tfrac12\log(8R),\qquad e(R,k)=\frac{H(R)^2}{2k^2}.
$$
Take $s_X$ to be the largest positive root of $A_X(s)=2$. Only even moments through $2k+2$ occur. The trace is finite, including for infinite rank, because of the factor $X^2$. At $s\ge L$ the reading is at most one and at $s\downarrow0$ it diverges. It is polynomial in $s^{-2}$, so the root exists. At least one eigenvalue of modulus $L$ contributes weight at least $1/R$. Consequently
$$
 s_X < L \le s_X\cosh\left(\frac{\operatorname{arcosh}\sqrt{2R}}{k}\right)
 \le s_X\exp(e(R,k)). \tag{2}
$$
Here $\operatorname{arcosh} x\le\log(2x)$ and $\log\cosh t\le t^2/2$ by integration of $\tanh t\le t$. The same bound works at any positive root.

For certified arithmetic one may use a trial $s_-$ with $A_X(s_-)>2$ for the lower bound and a trial $s_+>s_-$ with $A_X(s_+)<2$ for the upper. This adds $\log(s_+/s_-)$ to the log width. Pairs arbitrarily close in ratio exist by a sign-changing root, with strict tests certifiable given arbitrarily refinable input intervals. No monotonicity within the spectrum is necessary. The moment combinations can have very large cancellations. For instance the highest coefficient of $C_k(x)^2$ is $4^{k-1}$.

Apply (2) to $P$ and $W=\bigwedge^2 P$, the restriction of $P\otimes P$ to antisymmetric vectors. On a wedge basis $W$ has eigenvalues $\lambda_i\lambda_j$ for $i<j$. Hence
$$
 m_j(P)=Z(j),\qquad m_j(W)=\tfrac12(Z(j)^2-Z(2j)),\qquad
 \|W\|=\lambda_0\lambda_1.
$$
In particular the vacuum squared is removed before polynomial filtering. With $G=2\log s_P-\log s_W$ the interval is
$$
 \boxed{\quad \max(0,G-e(R_W,k))\ \le g\le\ G+2e(R_P,k).\quad} \tag{3}
$$
One can take the smaller of the measured $m_2^2/m_4$ and the corresponding bound in Section 3. This is a full-space transfer measurement, independent of overlap with a prescribed word. A common factor $c^j$ on $Z(j)$ leaves (3) unchanged.

## 3. Wilson bounds in two spatial dimensions

We give details to make the required degree independent of spectral data. We adapt the quaternion features and local two-band argument of [#6454, part 3](https://github.com/DTitovAI/physics-commons-research/blob/1966efbd4fca0e095c292da37962be9c260d9578/pc-141-ym-e1-thermal-resolution/3-local.md). Here the period-one count and the spatial incidence numbers are for a two-dimensional slice.

Identify $SU(2)$ with the unit three-sphere. Before gauge projection the transfer is $P_f=M C M$ on the product Haar space of $2V$ spatial links. $M$ multiplies by the square root of the spatial weight and $C$ is the product of the one-link kernels $k_\beta(x,y)=\exp[-\beta(1-x\cdot y)]$. The temporal gauge integrations implement projection onto invariant functions. The operator commutes with that projection, and its restriction is $P$. Gluing gives $Z(j)=\operatorname{Tr}P^j$. Indeed the expansion of the exponential in tensor powers of $x\cdot y$ gives positive feature kernels with summable diagonal traces (sum one for a link). Tensor products, multiplication on both sides and averaging by the projection thus give the trace formula also for one step. The continuous kernel before projection is strictly positive. A real maximizing eigenfunction cannot change sign by comparison with its absolute value, and a nonnegative one is everywhere positive. Orthogonality then gives simplicity. Its normalized positive eigenfunction $\Omega$ is invariant by uniqueness, so $\|P_f\|=\lambda_0$.

### 3.1. Normalized trace

Write $\delta=\beta^{-1/2}$ and $\alpha(t)=\int k_t(x,y)\,dx$. A geodesic ball of radius $r\le1$ has Haar mass at least $r^3/16$, and any ball of radius $r>0$ has mass at most $r^3$. These follow from the angular density $(2/\pi)\sin^2\theta$. Also
$\alpha(t)\le10\min(1,t^{-3/2})$ for $t>0$, using $1-\cos\theta\ge2\theta^2/\pi^2$ and the Gaussian integral.

On the set where all links have angle at most $\delta$, spatial squares have angle at most $4\delta$ and each temporal comparison costs at most $2\delta$. The normalized indicator as a trial on the **unprojected** space gives
$$
 \lambda_0\ge e^{-12V}(\delta^3/16)^{2V}.
$$
In the period-one trace keep the temporal plaquettes along a spanning tree of the spatial graph. Dropping other temporal factors increases the integral. Integrate the corresponding vertex time links from the leaves inward. Each leaf variable occurs once in the retained edge comparison and gives $\alpha(\beta)$ by Haar invariance. The last time link is free. From the spatial plaquettes drop one and use a dual spanning tree rooted at that face. Integrate the spatial edges dual to tree edges **from the deleted root outward**, first removing each adjacent square with its edge to the root, then its children. This gives $\alpha(\beta)^{V-1}$ since the parent square has already been removed. Thus
$$
 Z(1)\le\alpha(\beta)^{2V-2},\qquad
 \log \operatorname{Tr}(P/\lambda_0)\le (12+2\log160)V+3\log\beta\le K. \tag{4}
$$
The time-one torus in this estimate is just the trace with the indicated gluing. Only even periods enter (3).

### 3.2. A uniform local excitation for $\beta\ge1$

We show $\lambda_1/\lambda_0\ge e^{-9000}$. For $1\le\beta\le1024$ replace the four temporal kernels on the four distinct links of one spatial plaquette by one, denoting the resulting operator by $P'$. Its positive normalized top vector $\psi$ is invariant and its top value is at least $\lambda_0$ by pointwise domination. Let $f$ be half the plaquette trace. The constant feature and the product of four linear features give the form bound
$$
 P_f\succeq e^{-4\beta}(P'+\beta^4 f P' f/64).
$$
In the product of four quaternion coordinate features the real part of the oriented product has squared coefficient norm 64. For any choices of three basis quaternions precisely one fourth gives real part of modulus one. Projection onto this coefficient direction proves the bound. The eigenfunction equation makes $\psi/M$ independent of the selected links. Under $\psi^2$ the conditional density of one such link is at least $e^{-4\beta}$ with respect to Haar since two spatial squares contain it. Its Haar variance for $f$ is $1/4$. Hence $\operatorname{Var}_{\psi^2}(f)\ge e^{-4\beta}/4$ by minimizing squared distance to constants. The smaller Gram eigenvalue of $\psi,f\psi$ is at least half this variance by determinant over trace. Retaining the top projector of $P'$ in both terms and using min-max on invariant vectors yields
$\lambda_1/\lambda_0\ge e^{-8\beta}\min(1,\beta^4/64)/8>e^{-9000}$.

For $\beta\ge1024$ let $A,B$ be the two alternating unions of bands in the plaquette angle divided by $\delta$. Use intervals of radius one centered at $2+20j$, $j\ge0$, fully inside $[0,\pi/\delta]$, with even and odd $j$ respectively. Each angle lies within 42 scaled units of a center of either prescribed parity. The sets are separated by at least $18\delta$ in actual angle.

Under $\Omega^2$, condition on all spatial links but one of the four. The resulting one-link density is a mixture of $k_\kappa(x,y)/\alpha(\kappa)$, $0\le\kappa\le4\beta$ (with the uniform convention at zero). Indeed square the eigenfunction integral using two independent neighboring slices. The two spatial and two temporal contributions depending on this link are linear in its quaternion coordinates in the exponent. All mixing weights are nonnegative. The plaquette as a function of this link is an isometry of the sphere. For one mixture component let $r=\min(1,\kappa^{-1/2})$, with $r=1$ at zero. For each $x$ within $r$ of $y$, a ball of radius $\delta$ inside the desired band lies within $44\delta$ of $x$ by moving along a radial geodesic of the plaquette. By integrating over $x$ and reversing the order, the band has Haar mass at least
$r^3/(256\cdot44^3)$ inside the ball of radius $r+44\delta$ around $y$. Indeed each $x$ contributes at least $\delta^3/16$ and the reverse multiplicity is at most $(44\delta)^3$. There the component density is at least
$e^{-89^2/2}/(10r^3)$ since $\sqrt\kappa(r+44\delta)\le89$. Each band has probability at least $e^{-4100}$.

Halve $\beta$ in just the four selected temporal kernels to form $P''$. The ambient Gaussian Fourier density for $k_{\beta/2}$ on $\mathbb R^4$ divided by that for $k_\beta$ is at most four, by the variances $\beta/2,\beta$ in frequency space. Restriction to the sphere and the product representation give $0\preceq P''\preceq4^4 P_f$. On the cross region the four chord lengths $d_i$ satisfy
$18\delta\le(\pi/2)\sum_i d_i$, by the triangle inequality on the group. Thus there $P_f(x,y)\le e^{-81/\pi^2}P''(x,y)$ pointwise. For the two normalized restrictions of $\Omega$ to the bands, Cauchy-Schwarz in the $P''$ form bounds the cross term by at most $4^4 e^{-81/\pi^2}<1/2$ times the geometric mean of the two $P_f$ diagonal terms. Each diagonal is at least $\lambda_0 e^{-4100}$ by projection onto $\Omega$. Both vectors are invariant. Min-max on their span proves the claim.

Consequently $R_P=e^K$ and $R_W=e^{2K+18000}$ are permissible in (2). Indeed $m_2(P)\le \lambda_0^2 e^K$ and $m_2(W)\le m_2(P)^2/2$. Inserting these bounds in (3) proves (1).

### 3.3. Uniform survival of all bounded-degree spatial polynomial states

**Theorem 3.** Fix integers $p,D_0\ge1$. There is $\rho=\rho(p,D_0)>0$ independent of the rectangle, time period and $\beta\ge1$ with the following property. On one time slice take a gauge-invariant polynomial in quaternion coordinates of at most $p$ spatial links with degree at most $D_0$ in each link. Coefficients and the chosen links may change arbitrarily with the lattice. Let $Q$ be that polynomial centered in the given law. For any periodic time length $N\ge2$ put
$$
 B_N(j)=\mathbb E[\overline{Q(0)}Q(j)].
$$
Then
$$
 B_N(j)\ge\rho^{\,j} B_N(0),\quad 0\le j\le N. \tag{4a}
$$
The same holds at all nonnegative integer lags in the finite-section ground state, and at each fixed lag in periodic limits at fixed coupling for a fixed local polynomial. In particular for the spatial half-trace of one plaquette,
$$
 \beta^2 B_N(j)\ge 2^{-44}\rho(4,1)^j. \tag{4b}
$$
The normalization in (4b) is for **squared** fluctuations. This is a statement on lattice time. It also holds in the indicated ground-state and periodic limits. The plaquette example is a spatial scalar. Its identification with a specified continuum scalar field is a further question.

**Proof.** We prove a one-step estimate allowing any constant term, hence any centering. Let the chosen set contain $p$ links, reducing $p$ and taking the minimum of the resulting constants if necessary. For $t>0$ let $P_t$ be $P_f$ with the temporal coefficient on just these links multiplied by $t$. In particular $P_1=P_f$. Put $R=P_f^{N-1}\Pi$ with $\Pi$ the spatial gauge projection. This operator is positive in form order and has a nonnegative kernel. Write
$$
 dJ_t(x,y)=P_t(x,y)R(y,x)\,dx\,dy,\quad
 A_t=\int |Q(x)|^2\,dJ_t,\quad
 U_t=\int |Q(x)Q(y)|\,dJ_t,\quad
 H_t=\int\overline{Q(x)}Q(y)\,dJ_t .
$$
These are unnormalized. Gluing gives $A_1=Z(N)B_N(0)$ and $H_1=Z(N)B_N(1)$. We have $0\le H_t\le U_t\le A_t$: the first inequality follows from positivity of $P_t,R$ and the trace with multiplication by $Q$ and its adjoint, and the last from symmetry. Both $H_t$ and $U_t$ are positive linear functionals of $P_t$ for fixed $R$, using $Q$ and $|Q|$ respectively.

Set $\delta=\beta^{-1/2}$ and $r^2=\beta\sum_{i=1}^p |x_i-y_i|^2$ on the marked links. We will prove, with a common constant $C\ge1$ depending only on $p,D_0$,
$$
 A_1\le C U_1,\qquad
 2(A_t-H_t)=\int|Q(x)-Q(y)|^2\,dJ_t\le (C/t) U_t\quad(t\ge1). \tag{4c}
$$

**Local polynomial comparison.** Use the unit Euclidean ball $B$ in $\mathbb R^{3p}$ and the product rotations $g(z)_i$ acting on the left with quaternions
$$
 g(z)_i=\frac{(1-\delta^2|z_i|^2,\,2\delta z_i)}{1+\delta^2|z_i|^2}.
$$
For $S_x=\sup_{z\in B}|Q(g(z)x)|$ and analogously $S_y$, every half ball $B^+$ through the origin satisfies
$$
 S_x S_y\le C_1\int_{B^+}|Q(g(z)x)Q(g(z)y)|\,dz. \tag{4d}
$$
Indeed both functions have the common denominator $\prod_i(1+\delta^2|z_i|^2)^{D_0}$ between 1 and $2^{pD_0}$ and numerators of bounded degree. Normalize the two nonzero numerators independently in supremum norm. The pairs of normalized polynomials and the half-ball directions form a compact set. The integral of the absolute product is continuous there and cannot vanish, since a product of two nonzero polynomials cannot vanish on an open ball. Zero functions cause no difficulty. This argument is uniform under coefficient cancellation.

For some finite $b_0,C_2$ depending only on the same parameters,
$$
 |Q(x)|^2\le C_2(1+r)^{b_0} S_x S_y,\qquad
 |Q(x)-Q(y)|^2\le C_2 r^2(1+r)^{b_0} S_x S_y . \tag{4e}
$$
To see the first, reach $x$ from $y$ along one great circle per link, with target angles $\theta_i\le (\pi/2)|x_i-y_i|$. In these angles the polynomial is trigonometric of degree at most $D_0$ in each coordinate. Interpolate on a product grid of $2D_0+1$ equally spaced samples per coordinate in $[0,\delta/(4\sqrt p)]$. All samples lie in the chart ball since $\tan(\theta/2)\le\theta$ on that interval. Multiplication by the degree-$D_0$ phase gives ordinary interpolation in $e^{i\theta}$. Each Lagrange factor has denominator bounded below by a constant times $\delta$ and numerator at most $|\theta_i|+\delta$. Thus $|Q(x)|\le C_3(1+r)^{2pD_0}S_y$. Use also $|Q(x)|\le S_x$ and interchange $x,y$. This proves both estimates for $r\ge1/4$. For $r<1/4$ the target lies in the chart with $|z|\le(\pi/2)r$. First derivatives on the chart ball are at most a constant times $S_x$ by finite-dimensional polynomial norm equivalence and the bounded denominator and its derivatives. Hence the difference is at most $C_4r S_x$ and also $C_4r S_y$, proving (4e).

**Common rotations under the Wilson integral.** Open $R$ into its $N-1$ factors with one boundary gauge integration. Freeze all other variables. The $p$ selected temporal kernels in $P_t$ are invariant under $(x_i,y_i)\mapsto(g(z)_i x_i,g(z)_i y_i)$. The log of the remaining positive weight has Hessian in $z$ bounded on $B$ by a constant depending only on $p$. Indeed only the incident spatial squares and the adjacent outer temporal terms change. There are at most $6p$ full plaquette weights counting half weights by their combined incidences. Each is a trace of a product of at most four unit quaternions or their inverses with possible fixed gauge rotations. Differentiating twice costs $O_p(\delta^2)$ before the factor $\beta$. This also covers $N=2$, with the other temporal comparison joining the two boundary slices. Choose the half ball where the linear part of the log change is nonnegative. Taylor's formula bounds the rotated weight below by a fixed positive multiple of the original on that half.

Use (4d)–(4e) pointwise with this half ball. Replace the original weight inside the bound by the rotated one at a constant cost, then enlarge the half ball to the full ball. For each $z$ change both sets of link variables by Haar invariance. The distance $r$ is invariant. We obtain
$$
 A_t\le C_5\int(1+r)^{b_0}|Q(x)Q(y)|\,dJ_t,\qquad
 2(A_t-H_t)\le C_5\int r^2(1+r)^{b_0}|Q(x)Q(y)|\,dJ_t .
$$
Now $dJ_t=e^{-tr^2/4}dJ_{t/2}$. For $t\ge1$ the exponential absorbs the first polynomial at constant cost and the second at cost $O(1/t)$. The selected kernels together restrict a Gaussian on $\mathbb R^{4p}$ of Fourier variance $t\beta$. The Fourier density at half this variance is at most $4^p$ times the original, so $P_{t/2}\preceq4^p P_t$. The order is preserved under restriction, tensoring the remaining positive kernels and multiplication by $M$ on both sides. Apply this form order to $U_{t/2}$ to prove (4c).

**Return to the actual Wilson coupling.** Fix $L\ge2C$. Then $H_L\ge3U_L/4$. In form order
$$
 L^{-2p}P_1\preceq P_L\preceq G_L P_1+\tfrac14 P_{2L},
 \qquad G_L=\exp(2L\log(4^{p+1})).
$$
For the lower bound use the minimum ratio of the Gaussian Fourier densities. For the upper bound, when $|\xi|^2\ge4L\beta\log(4^{p+1})$ the density at variance $L\beta$ is at most one quarter of that at $2L\beta$. Inside that sphere it is bounded by $G_L$ times that at $\beta$. On the other hand $U_{2L}\le U_L$ by **pointwise** kernel comparison. Thus
$$
 G_L H_1\ge H_L-H_{2L}/4\ge U_L/2\ge L^{-2p}U_1/2
 \ge L^{-2p} A_1/(2C).
$$
This gives a strictly positive $\rho$ for one step. It can be decreased to be below one. All constants are independent of the exterior volume and of $\beta$.

In a physical eigenbasis $Z(N)B_N(j)=\sum_{i,k}\lambda_i^{N-j}\lambda_k^j|Q_{ki}|^2$. The sequence is log-convex by Cauchy-Schwarz, including the endpoints. This gives (4a) by the one-step estimate, with zero variance trivial. At fixed spatial section let $N\to\infty$ using simplicity and trace class. Fixed local correlations and their centers also pass to periodic weak limits at fixed coupling.

**The scalar size.** Given the other links, a single spatial link has a density $k_\kappa(x,y)/\alpha(\kappa)$ with $0\le\kappa\le4\beta$. The selected plaquette is an isometry in that link. Put $r_0=\min(1,\kappa^{-1/2})$ with value one at zero. For any center $c=\cos\theta_0\in[-1,1]$ one can place a ball of radius $r_0/16$ within distance $r_0$ of the density mode on which $|\theta-\theta_0|\ge 3r_0/16$. Use as possible centers the mode and the point displaced by $r_0/2$ along a radial meridian in the direction with more angular room. One of their angles differs by at least $r_0/4$. The ball has probability at least $e^{-1/2}/(16^4\cdot10)>2^{-21}$ by Section 3.1. On it $|\theta-\theta_0|\ge\delta/16$ and
$|\cos\theta-\cos\theta_0|\ge2|\theta-\theta_0|^2/\pi^2\ge\delta^2/2048$.
The conditional second moment about any such center is at least $2^{-44}\delta^4$. Taking the global center gives (4b).

In the ground-state spectral measure of a nonzero centered polynomial of this type at least $\rho/(2-\rho)$ of its normalized weight lies at transfer values at least $\rho/2$, by its first moment. This gives a finite upper scale in lattice energy even for linear combinations that nearly cancel. It supplies no positive lower energy and no finite upper scale in physical units as $a\to0$.

## 4. Exact short-period ambiguity for positive transfers

The inverse-square scale is already familiar in finite largest-root approximation, see [Anari, Oveis Gharan, Saberi and Srivastava](https://arxiv.org/abs/1704.03892). Here is a direct construction in the transfer formulation. It also allows one gap to be arbitrarily close to zero while all prescribed short unmarked periods agree.

Fix an integer $m\ge 2$, $0<d\le m$, and $N=\lceil 16m^2 e^d\rceil$. For every $0<\eta\le1$ there are two real symmetric, positive definite **strictly entrywise positive stochastic** matrices of size $mN+2$ with identical traces of powers $1,\ldots,m$. Their top eigenvalue is one and simple. Their log gaps differ by
$$
 \log\frac{2+\cosh(d/m)}{3} \ \ge\ \frac{d^2}{7m^2}. \tag{5}
$$
The smaller gap is $\log(1+\eta/(2+\cosh(d/m)))$.

To construct the two lists, put $\theta_i=(i-1/2)\pi/m$, $1\le i\le m$. Use $N$ copies of each $\cos\theta_i$ and one extra point 1 in the first list. In the second replace 1 by $x_*=\cosh(d/m)$ and move each group to $\cos(\theta_i+v_i)$. Matching Chebyshev sums through degree $m$ requires
$$
 S v=h+R(v),\quad S_{ji}=\sin(j\theta_i),\quad h_j=\frac{\cosh(jd/m)-1}{jN},
$$
$$
 R_j(v)=\sum_i \frac{\cos(j(\theta_i+v_i))-\cos(j\theta_i)+j v_i\sin(j\theta_i)}{j}.
$$
The rows of $S$ are orthogonal with squared lengths $m/2$ except the last of squared length $m$, by product-to-sum and summing the geometric progressions at the half grid. Hence $\|S^{-1}\|_{\infty\to\infty}\le2$. On the sup ball of radius $r=1/(4m^2)$, $R$ vanishes at zero and has Lipschitz constant at most $m^2 r$ by differentiating. The fixed point map contracts by at most $1/2$ and its value at zero has norm at most $2e^d/N\le r/2$. Its fixed point gives exact agreement for every polynomial through degree $m$, including constants.

Now map all entries by $x\mapsto(2+x)/(2+x_*+\eta)$ and append one eigenvalue 1 to each list. The extra point supplies the second eigenvalue in each. Inequality (5) follows from $\cosh t\ge1+t^2/2$ and $\log(1+u)\ge u/(1+u)$. To realize any such sorted positive list $1=\mu_1>\mu_2\ge\cdots\ge\mu_D>0$, partition $D$ points successively into $j$ cells, splitting one cell at each step. Let $E_j$ average uniformly within each cell. With $\mu_{D+1}=0$ take $\sum_j(\mu_j-\mu_{j+1})E_j$. The nested projection increments have rank one and give the prescribed spectrum. The first term makes all entries positive. This proves the claim. For $\log m\le d\le m$ the log dimension is of order $d$, and even the trace divided by the norm has log of that order, since all eigenvalues exceed $1/5$. This is a worst-case comparison for positive transfers. It is **not** a Wilson-specific lower bound.

## 5. Connected pairs from repeated blank steps

Use $T=P/\lambda_0$, $T\Omega=\Omega$, $v_j=\lambda_j/\lambda_0$. A bounded gauge-invariant slab mark of width $w\ge0$ gives an operator $\widetilde A$ by weighted propagation through the slab, with adjoint given by reflected conjugation. Set $A=\widetilde A/\lambda_0^w$. The blank is $T^w$. A known supremum bound $M_A$ on the slab function bounds $\|A\|$ by pointwise domination and the positive kernel, also for multiplication at width zero. The bound may depend on the cutoff.

For $\ell\ge1$ write
$$
 B(\ell)=\langle A\Omega,T^\ell A\Omega\rangle-|\langle\Omega,A\Omega\rangle|^2
 =\sum_{j>0} v_j^\ell |A_{j0}|^2.
$$
Take two independent copies, $S=T\otimes T$, $\omega=\Omega\otimes\Omega$ and
$X=(A\otimes T^w-T^w\otimes A)/\sqrt2$.
Then
$$
 \langle\omega,X^* S^\ell X\omega\rangle=B(\ell). \tag{6}
$$
This is the two diagonal terms minus the two cross terms divided by two. It eliminates the vacuum mean even for complex marks.

For a finite real linear combination $d_F=\sum_i c_i B(\ell_i)$ with all lags of one parity, take $h=2w+\max_i\ell_i$, $p_i=(h-2w-\ell_i)/2$, and define
$$
 D=S^h,\qquad F=\sum_i c_i S^{p_i}X^*S^{\ell_i}X S^{p_i},\qquad
 M_F=2M_A^2\sum_i |c_i|.
$$
Thus $F$ is self-adjoint trace class, $\|F\|\le M_F$ and $\langle\omega,F\omega\rangle=d_F$. Put $\widetilde S=P\otimes P$, $\Lambda=\lambda_0^2$ and $\widetilde F=\Lambda^h F$, $\widetilde D=\widetilde S^h$. All tilded objects use **raw** weights, replacing every step in each copy before multiplying. Each term occupies exactly $h$ steps per copy. Traces of their products are periodic integrals by gluing, equivalently sums of products of single-copy marked traces. Width-zero boundary factors are multiplied at the common slice. No vacuum quantity is needed to form them.

### A single marked block with a certified exterior filter

From (2) on $P,W$ take $c=s_W\exp(e(R_W,k))\ge\lambda_0\lambda_1$. If $d_0=\log(s_P^2/c)>0$, all non-top eigenvalues of $\widetilde S$ lie in $[0,c]$ and $\Lambda/c\ge e^{d_0}$. For any integer $n\ge1$ set
$$
 f_n(x)=x^2 C_n(x/c)^2,\qquad
 Y_n=\frac{\operatorname{Tr} f_n(\widetilde S)\widetilde F}
 {\operatorname{Tr} f_n(\widetilde S)\widetilde D}.
$$
Then
$$
 |Y_n-d_F|\le 8M_F\exp(2K-2n\sqrt{2d_0}). \tag{7}
$$
Indeed the top contribution cancels in the subtraction. On the complement the filter is at most $x^2$ and the diagonal of $F-d_F D$ has modulus at most $2M_F$. The denominator after removing $\Lambda^h$ is at least $f_n(\Lambda)$. Use $\operatorname{Tr}S^2\le e^{2K}$ and $C_n(e^{d_0})\ge e^{n\sqrt{2d_0}}/2$ since $\cosh\sqrt{2d_0}\le e^{d_0}$. Only periods through $h+2n+2$ are needed for this step. Strict positivity of $d_0$ is eventually certified at every fixed cutoff with exact or sufficiently refined integrals, since $g>0$ there and (3) shrinks to $g$. The degree needed to see positivity need not be bounded uniformly.

## 6. Repetitions of the mark without a gap input

Use the same two-copy $D,F$ but now take a source strength $t>0$ and read the even traces of $\widetilde D\pm t\widetilde F$. Each is a single cyclic product of identical signed blocks. This uses higher marked moments as the degree grows. Division by the two ordinary partition functions of that common period gives an expectation in two independent periodic systems.

Use (2) on $Y_\pm=\widetilde D\pm t\widetilde F$ and $\widetilde D$ and set
$$
 U_\pm=\frac{s_{Y_\pm}\exp(e(R_{Y_\pm},k))}{s_{\widetilde D}}.
$$
For an exactly zero $Y$ take the corresponding $U=0$. Equivalently restrict to $t M_F<1/2$, so both norms after normalization are at least $1/2$. The variational principle at $\omega$ gives
$$
 \boxed{\quad (1-U_-)/t\ \le d_F\le\ (U_+-1)/t.\quad} \tag{8}
$$
For example $1-t d_F\le\|D-t F\|\le U_-$. The raw normalization cancels between equal widths. For each sign, with $N_\pm=\|D\pm t F\|$, one has
$$
 N_\pm\le U_\pm\le N_\pm\exp\{e(R_{\widetilde D},k)+e(R_{Y_\pm},k)\}.
$$
All ranks here can be bounded from second and fourth traces. For bounded slab functions there is also an a priori bound. In the projected kernel representation the absolute value of the marked kernel is bounded by the supremum of the mark times the blank kernel. Products and sums then give $|\widetilde F(x,y)|\le M_F\widetilde D(x,y)$, including multiplication marks by the positive separation. Thus for $tM_F<1/2$ one can take $R_{Y_\pm}=9e^{2K}$ and $R_{\widetilde D}=e^{2K}$. This follows by the Hilbert-Schmidt integral and the lower bound on $N_\pm$.

At each fixed cutoff the two endpoints of (8) approach $d_F$ by taking $t\downarrow0$ and choosing $k$ so that the exponential excess above is $o(t)$. To see this, the upper spectral value dominates the absolute value of any negative one since $D\ge0$ and $t\|F\|<1/2$. For the lower endpoint before norm enclosure,
$$
 L(t)=\frac{1-\|D-tF\|}{t}
 =\inf_{\|u\|=1}\left\{\langle u,Fu\rangle+\frac{\langle u,(I-D)u\rangle}{t}\right\}. \tag{9}
$$
Near minimizers as $t\downarrow0$ have deficit $O(t)$. On a fixed section simplicity and compactness make them converge up to phase to $\omega$. The upper endpoint follows by replacing $F$ by $-F$. In particular halving $t$ and refining the norm enclosures until the interval width is below a given positive tolerance terminates with sufficiently refinable readings. This requires no supplied eigenvalue separation. No cutoff-uniform speed of convergence of (9) is asserted.

### Which signals can be certified with a fixed source?

For any sequence of these transfers with $\sup_i\|F_i\|\le M<\infty$ define
$$
 b_i(\eta)=\inf_{\|u\|=1,\ \langle u,(I-D_i)u\rangle\le\eta}
                 \langle u,F_i u\rangle .
$$
For $M>0$,
$$
 \sup_{0<t<1/(2M)}\liminf_i L_i(t)=
 \lim_{\eta\downarrow0}\liminf_i b_i(\eta). \tag{10}
$$
Indeed $L_i(t)\le b_i(\eta)+\eta/t$. Conversely for $t<\eta/(2M)$, vectors outside the constraint have cost greater than $M$ and those inside cost at least $b_i(\eta)$. Take the indicated limits. For $M=0$ the assertion is trivial. Thus a strictly positive asymptotic lower margin via one fixed source and arbitrarily tight moment enclosures is equivalent to a uniform positive reading on **all** states of sufficiently small deficit. Source strength fixed here does not mean degree fixed.

Two finite spectral controls illustrate the distinction.

1. Take $T_i=J_i\otimes\operatorname{diag}(1,z)$ with $0<z<1$ fixed, $J_i=\operatorname{diag}(1,e^{-1/i},\ldots,e^{-1/i})$ of size $i$. Mark $A=I\otimes |1\rangle\langle0|$ at width zero, and take $F=X^*S^\ell X$ for a fixed $\ell\ge1$. The one-copy vacuum probability at any fixed period tends to zero and the gap tends to zero. On the subspace with both two-level factors in state 0, $F=z^\ell(J_i\otimes J_i)^\ell$ and $D=(J_i\otimes J_i)^\ell$. On its complement $D\le z^\ell I$. The subspace reduces $F$ by excitation count. The right side of (10) is $z^\ell$ because low-deficit vectors have vanishing weight outside the subspace as $\eta\downarrow0$. A strictly positive fixed-source certificate is therefore possible. The normalized source norms stay bounded away from zero and the dimension is $4i^2$, so $k$ of order $\log(2i)$ suffices for a fixed strict margin by (2).
2. With $T_i=\operatorname{diag}(1,e^{-1/i},z)$, a mark taking just the first basis vector to the third gives $B(\ell)=z^\ell$, while taking just the second to the third gives zero. In both cases all fixed finite periodic trace words in the marked and blank operators have the same limits by permutation of the two limiting top states. For the first mark the pair of second basis vectors has deficit tending to zero and gives zero signal. The right side of (10) is zero. This is why adaptive strengths may be essential. These are abstract controls, without any claim of Wilson realization.

## 7. What would suffice in the continuum

Consider $a\downarrow0$, $ab\to2/g_{\rm YM}^2>0$ and diverging physical spatial sides. Use the same sequence for all marks and statements. Choose integers $\ell,m$ with $m$ even, $a\ell\to t_0>0$ and $am\to d>0$. Use the intended physical normalization of the word at each cutoff. Both (7) and (8) permit errors tending to zero at each of the following fixed lag indices.

**A positive finite band.** For $0<u<v<1$ evaluate
$$
 J=-B(\ell+2m)+(u+v)B(\ell+m)-uv B(\ell).
$$
By (6) this integrates $(y-u)(v-y)$ against the positive measure with weights $v_j^\ell |A_{j0}|^2$ at $y=v_j^m$, $j>0$. A certified lower value $J\ge\delta>0$ implies at least $4\delta/(v-u)^2$ mass in $u<y<v$. With bounded $B(\ell)$ the measures have weakly convergent subsequences on $[0,1]$. A persisting lower value implies the same bound in that open band for every limit by integrating the continuous polynomial anew. This detects weight at finite positive energy, even if there is also weight arbitrarily close to zero energy. It excludes a purely coincident contact explanation for that limiting signal.

**A restricted lower edge.** Let $b_j$ denote joint limits of $B(\ell+jm)$ for $j\ge0$ along such a subsequence. These are the moments of the limiting measure. For fixed $0<q<1$,
$$
 b_{j+1}\le q b_j\ \text{ for every }j\ge0
 \quad\Longleftrightarrow\quad \operatorname{supp}\mu\subset[0,q]. \tag{11}
$$
Indeed iteration gives $b_j\le b_0q^j$ which excludes any positive mass on $[q+\epsilon,1]$. The reverse implication is immediate. Each inequality has a same-width mark test for $qB(\ell+jm)-B(\ell+(j+1)m)$, allowing vanishing errors before taking each fixed $j$ limit. In particular $b_1>0$ and (11) imply a nonzero finite-energy measure with bottom in
$$
 [-\log(q)/d,\ -\log(b_1/b_0)/d].
$$
Here $y=0$ is discarded as escape to infinite energy. When (3) yields $\liminf g/a\ge\gamma>0$ one can take $q=e^{-\gamma d}$ for every word with bounded first reading, without separate tests at all $j$. For example, in physical units choosing $k\sqrt a/(K+18000)\to\infty$ makes the error in (3) divided by $a$ vanish. No assertion that the resulting numbers stay above a positive constant follows from their precision.

**Identification.** If the limits agree with the corresponding separated vacuum pairs of a reconstructed OS hierarchy, (11) for one word bounds its cyclic spectral support by the spectral theorem applied to $e^{-dH}$ after positive-time smoothing. The factor $e^{-t_0 H}$ loses no finite-energy support. For a whole sector require the same $q$ on a family of centered words spanning it densely. The spectral projection below $-\log(q)/d$ kills each vector and therefore that sector. If this holds on a dense span in $\Omega^\perp$, the vacuum is unique and the full lower bound holds. A surviving $b_1>0$ gives finiteness of the edge. These are implications with specified matching hypotheses. Existence and identification of the local hierarchy, passage from contact fluctuations to a nonzero separated scalar, and the positive uniform lower estimate in physical units all remain open. Neither YM-E3 nor PC-141 is solved.
