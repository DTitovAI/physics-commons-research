# A quadratic period bound for balanced Dyck adsorption

Denis Titov (DTitovAI) · [PC-91553](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91553)

**Theorem 1.** There is an absolute $C$ such that whenever $k\ge 2$ and $T\ge C k^2$, the maximizers of the adsorption threshold among the $k$-subsets of $\mathbb Z/T$ are exactly the translates of
$$
 B=\{\lfloor iT/k\rfloor:0\le i<k\}.
$$
There is no arithmetic restriction on the remainder of $T$ modulo $k$. The constant is existential.

**Theorem 2.** At any density, if two maximizers have $k-2$ sites in common, their two pairs of unmatched sites must alternate in cyclic order.

**Theorem 3.** The floor set maximizes the threshold for $T=qk\pm 2$ with integer $q$ sufficiently large, uniformly in $k>2$. More generally take $1\le h<k$ and $q\ge C h^6$. For $T=qk-h$ this conclusion holds if $h=3$ or $h$ divides $k$. Uniqueness is not asserted here. In particular $q$ can stay fixed for two or three defects as $k$ increases.

These are partial results. The sufficient period for arbitrary remainders goes from $C k^{13/2}$ [K] to $C k^{5/2}\sqrt{\log(2k)}$ [T] to $C k^2$ here. Sections 1–3 build on the spatial resolvent method of [T]. We track the sup norm of the gap errors and separate the local variation of each eigenvector from its overall oscillation. Section 4 uses a new first crossing at half the worst gap error. Section 5 gives a restriction on ties at every density. Section 6 builds on the one-defect expansion of [T] and compares several defects by transfer matrices. The general question at comparable densities is open.

## 1. Setup and inputs

We use the marked-contact reduction of [Z]. Write $K(l)=4^{-l}\binom{2l}l/(l+1)$ at integers. For ordered positions $n_{i+k}=n_i+T$, the critical **increment** $w_c$ in the reward $1+w$ is the reciprocal of the Perron root of the matrix with entries $\sum_{\ell\ge1,\ n_i+\ell\equiv n_j\bmod T}K(\ell)$. This follows by expanding in marked contacts, with arbitrary Dyck excursions between successive marks. The zero-length step is excluded throughout.

Put $m=T/k$, $s_i=n_i/m=i+x_i$, $x_{i+k}=x_i$, $g_i=s_{i+1}-s_i$. For positive real gaps write
$$
 K_m(y)=\int_0^\infty e^{-ty}d\eta_m(t),\qquad
 d\eta_m(t)=\frac{2}{\sqrt\pi}e^{-t/(2m)}\sqrt{m(1-e^{-t/m})}\,dt,
 \qquad (A(x)v)_i=\sum_{l\ge1}K_m(s_{i+l}-s_i)v_{i+l}.
$$
At the lattice positions this multiplies the matrix of [Z] by $\sqrt\pi m^{3/2}$, by the beta integral. Minimize $\lambda(x)=\rho(A(x))$. Throughout §§1–4 take $m\ge2$. Letters $c,C$ denote positive absolute bounds which can change from line to line. We use $K_m^{(a)}(y)=O_a(y^{-3/2-a})$ for $y>0$ and $K_m(y)\asymp y^{-3/2}$ for $y\ge1$, by the density bound $C\sqrt t$ and its matching lower bound up to $t=1$.

Here are the two inputs from [S, K, T], with details to specify the uniformity needed.

1. At an integer minimizer, when $m$ is at least a sufficiently large constant times $\sqrt k$,
$$
 \sum_i (n_{i+1}-n_i-m)^2\le C_0 k. \tag{1}
$$
Indeed the floor competitor has $\lambda\le\lambda(0)+C/m^2$. Test its quadratic form on the real unit Perron vector. In each jump $l$ apply $2ab\le a^2+b^2$ with the factors $e^{t x_i}$ and $e^{-t x_{i+l}}$ attached to the vector entries. The sum over $i$ costs at most $\cosh(2t/m)$, with $|x_i|\le 1/m$. For $m\ge4$ the integrated excess is $O(m^{-2})$ by the density bound. Conversely, averaging the eigenvector ratios in each jump and using AM–GM gives at least $K_m(l)$ by log convexity. Retain the excess at $l=1$ and use $e^a-1\ge a$. Thus for $F=\log K_m$ the sum of $F(g_i)-F(1)-F'(1)(g_i-1)$ is at most $Ck/m^2$. On $[1/2,3/2]$, $F''$ is bounded below by a positive constant, by the variance of the tilted measure on two separated subintervals of $(0,1)$. Outside, the tangent remainder is uniformly bounded away from zero by convexity. This proves (1).

2. For $i\ne j$, write $d=d(i,j)=\min(|i-j|,k-|i-j|)$ using representatives in one period. At the flat configuration,
$$
 k\lambda_{ij}(0)\le -c_0(1+d)^{-5/2}, \tag{2}
$$
where subscripts denote positional derivatives. We use [S, (4)] and the moment argument of [K] at the actual distance. Namely on $L^2(\eta_m)$ let $E$ multiply by $e^{-t}$, $b=e^{-t/2}$, $w=1/\lambda(0)$, $D=E+w b\otimes b$, $u=tb/(1-E)$, $z=(I-D)u$. The weighted Cauchy inequality gives $0\le D\le I$. Formula (4) of [S] for finite mixtures, dropping nonnegative terms, gives $-k(\log\lambda)_{ij}(0)\ge w\langle z,D^{d-1}z\rangle$. For the passage to the integral, truncate away from zero and infinity and take positive quadratures as in [S, §4]. For fixed $k,m$ the entries and first two derivatives converge by the geometric sums, and the displayed moment uses finitely many integrable scalar products of $b,u$ with powers of $E$. The gradient vanishes by cyclic and translation invariance, so the same bound for $-k\lambda_{ij}(0)$ has prefactor one.

For clarity, $a_j=\langle u,D^j u\rangle\asymp(1+j)^{-1/2}$ uniformly. For $0<s\le1$ and $R_s=(1+s-E)^{-1}$ the generating sum is
$$
 \sum_{j\ge0}\frac{a_j}{(1+s)^{j+1}}=
 \langle u,R_su\rangle+
 \frac{w\langle u,R_sb\rangle^2}{1-w\langle b,R_sb\rangle}
 \asymp s^{-1/2}.
$$
The denominator is $ws\int b^2/[(1-E)(1+s-E)]\,d\eta_m\asymp\sqrt s$, with the other scalar products of order one. Monotonicity gives the upper bound by keeping terms through $j$ at $s=1/(1+j)$. Taking $s=\delta/(1+j)$ for small absolute $\delta$ makes the terms before $j$ account for at most half the lower bound, and the remaining sum is at most $a_j/s$. Now $a_{j+h}\le a_j/2$ for $h$ a sufficiently large fixed multiple of $1+j$. Spectral Cauchy–Schwarz and $1-r^h\le h(1-r)$ give $a_j/2\le h\sqrt{a_j\langle z,D^j z\rangle}$, yielding (2).

## 2. The centered inverse on the cycle

Set $h_p(i)=(1+d(i,0))^{-p}$, using unnormalized cyclic sums in convolutions. For matrices a bound by $h_p$ means an entrywise absolute bound at the difference of the indices. Write $P_0={\bf1}{\bf1}^{\mathsf T}/k$. Let $R$ invert $\lambda(0)I-A(0)$ on mean-zero vectors, with zero value on constants. For a unit cyclic difference $\nabla$ in either index,
$$
 |\nabla^a R|\le C h_{1/2+a}\quad(a=0,1,2). \tag{3}
$$

Here are details to track the constant independent of the cycle. At nonzero frequencies the symbol before inversion is
$$
 b(\theta)=\sum_{l\ge1} K_m(l)(1-e^{il\theta}).
$$
Its real part is at least $c|\theta|^{1/2}$ for $0<|\theta|\le\pi$, using $l\asymp1/|\theta|$ away from zeros of $1-\cos(l\theta)$ near zero, and $l=1$ on the remaining compact range. Also $|b|\le C|\theta|^{1/2}$ by splitting at $1/|\theta|$. For derivatives $1\le j\le4$ the geometric series under the Laplace integral gives $|b^{(j)}|\le C_j|\theta|^{1/2-j}$, since near $t=0$ the differentiated integrand is bounded by $C_j\sqrt t/(t+|\theta|)^{1+j}$ and decreases exponentially for $t>1$.

The multiplier for $a$ differences divided by $b$ thus has derivatives of order $j\le4$ bounded by $C|\theta|^{a-1/2-j}$. Use a smooth periodic dyadic partition away from zero with shells $|\theta|\asymp r$ and cutoff derivatives $O_j(r^{-j})$, taking the part near $\pi$ as a single smooth outer shell. Sample on the $k$ frequencies, putting zero at the origin. A shell has at most $Ckr$ grid points when nonempty, $r\gtrsim 1/k$. Its kernel is bounded by $C r^{a+1/2}(1+rd)^{-4}$. Indeed use the direct sum or perform four periodic summations by parts, with fourth grid differences bounded by $C r^{a-1/2}(kr)^{-4}$ and $|1-e^{2\pi i d/k}|\gtrsim d/k$. Summing the shells gives (3).

We use these consequences. A vector $p$ centered at $i$ with $|p|\le C h_{5/2}(\cdot-i)$ and $\sum p=0$ gives
$$
 |Rp|\le C h_{3/2}(\cdot-i),\qquad
 |\nabla Rp|\le C h_{5/2}(\cdot-i).
$$
The same holds for $R^{\mathsf T}$. Indeed subtract the kernel at $i$ on summing. Up to half the observation distance use the first moment and the next difference of the kernel. Beyond it the subtracted part costs at most $C(1+d)^{-3/2}$ times the kernel bound at $d$. For the other part sum the kernel out to $2d$ against $C(1+d)^{-5/2}$ and use its bound at $2d$ on the remaining tail. Bounded distances use direct summation. Applying this cancellation once more to the first bound, using the second for nearby indices, for another such vector $q$ centered at $j$,
$$
 |q^{\mathsf T}Rp|\le C h_{5/2}(i-j). \tag{4}
$$
We will also use $h_{3/2}*h_p\le C h_p$ for $p=1/2,3/2$, by splitting at half the separation and twice the separation as above, and $h_{1/2}*h_{1/2}\le C\sqrt{k}\,h_{1/2}$ since one factor has distance at least half the separation.


## 3. Perturbing individual interactions

Put $\epsilon=\max_i |g_i-1|$. We claim, whenever $\epsilon\sqrt{k}$ is small enough, that
$$
 k\lambda_{ij}(x)\le -c h_{5/2}(i-j)
     +C\epsilon h_{3/2}(i-j)+C\epsilon^2 h_{1/2}(i-j)
       \qquad (i\ne j). \tag{5}
$$
In particular it is enough to control gaps, even along a crossing between two configurations with very different displacements.

Write $A=A(x)$ and $E_*=A-A(0)-(\lambda(x)-\lambda(0))I$. A jump of length $l$ changes length by at most $l\epsilon$, so the derivative bound for $K_m$ and the row-sum bounds for the root give $|E_*|\le C\epsilon h_{3/2}$. In folding tails to the cycle we used $\sum_{l\ge1,\ l\equiv i\bmod k}l^{-p}\le C_p h_p(i)$ for $p>1$.

Normalize the positive left and right eigenvectors $l,r$ to have mean one (from now on $l$ in matrix expressions denotes the left vector). Since $r=\mathbf 1+RE_*r$ and likewise on the left,
$$
 \|r-{\bf1}\|_\infty+\|l-{\bf1}\|_\infty\le C\epsilon\sqrt{k},
 \qquad \|\nabla r\|_\infty+\|\nabla l\|_\infty\le C\epsilon . \tag{6}
$$
This uses (3), with row sums $O(\sqrt{k})$ for the inverse and $O(1)$ for its difference. Let $N=l^{\mathsf T}r\asymp k$, $P=rl^{\mathsf T}/N$, and
$$
 G=(I-RE_*)^{-1}R=R+RE_*R+RE_*RE_*R+\cdots .
$$
By the convolution estimates and smallness of $\epsilon\sqrt{k}$, $|G|\le C h_{1/2}$. Both row and column sums of $G$ vanish. The reduced inverse $S$ for $\lambda I-A$ is
$$
 S=(I-P)G(I-P).
$$
Indeed $(I-RE_*)r=\mathbf1$ and $G(\lambda I-A)=I-r\mathbf1^{\mathsf T}/k$, which verifies the inverse on the complement of $P$ after projection.

Set $B_i=A_i(x)$, $p_i=A_i(0)\mathbf1$, $q_i=A_i(0)^{\mathsf T}\mathbf1$. Both $p_i,q_i$ are zero-sum by translation and cyclic symmetry, and bounded by $C h_{5/2}$ about $i$, since only the $i$th row and column of $B_i$ can be nonzero. More precisely
$$
 b_i=B_i r=r_i p_i+O(\epsilon h_{3/2}),\qquad
 a_i=B_i^{\mathsf T}l=l_i q_i+O(\epsilon h_{3/2}). \tag{7}
$$
The error from changing the kernel uses $l'\epsilon |K_m''|$ at jump length $l'$ and that from changing the vector uses (6) times the cyclic distance. At the central entry this sums a finite first moment. In particular $|l^{\mathsf T}B_i r|\le C\epsilon$ by another application of (6) and cancellation.

From (3)–(4), (7) and the series for $G$,
$$
 |Gb_j|\le C(h_{3/2}+\epsilon h_{1/2})\ \text{about }j,
 \qquad
 |G^{\mathsf T}a_i|\le C(h_{3/2}+\epsilon h_{1/2})\ \text{about }i.
$$
Indeed the zeroth term has this bound, one application of $R E_*$ gives $C\epsilon h_{1/2}$, and further terms cost a geometric factor $C\epsilon\sqrt k$. In particular the absolute sums are bounded. Expanding $G=R+RE_*G$, the $R$ term with one error in (7) uses one centered force, and with two errors it uses $h_{1/2}$. In $a_i^{\mathsf T}RE_*Gb_j$ the two outer bounds just obtained and $|E_*|\le C\epsilon h_{3/2}$ give the same total errors. Thus
$$
 a_i^{\mathsf T}G b_j
 =l_i r_j q_i^{\mathsf T}Rp_j+
 O\big(\epsilon h_{3/2}(i-j)+\epsilon^2 h_{1/2}(i-j)\big). \tag{8}
$$
The term with three powers of $\epsilon$ uses $\epsilon^3\sqrt{k}\le C\epsilon^2$.

Replacing $G$ by $S$ here costs at most $C\epsilon^2/\sqrt{k}$. For the two single projections, use $|a_i^{\mathsf T}r|,|l^{\mathsf T}b_j|\le C\epsilon$, and $|l^{\mathsf T}G b_j|,|a_i^{\mathsf T}G r|\le C\epsilon\sqrt{k}$ by zero sums, (6) and the bounded absolute sums. For the double projection, $|l^{\mathsf T}G r|\le C k\sqrt k$ already suffices. This cost is absorbed in (8).

Differentiating the simple Perron eigenvalue twice gives
$$
 N\lambda_{ij}= l^{\mathsf T} A_{ij}r+
 a_i^{\mathsf T}S b_j+a_j^{\mathsf T}S b_i .
$$
For $i\ne j$ the direct matrix $A_{ij}$ has only the two cross entries, bounded by $C h_{7/2}(i-j)$ and changed by $O(\epsilon h_{7/2}(i-j))$ using the third kernel derivative. By (4), (6), (8) and $N/k=1+O(\epsilon\sqrt{k})$, the absolute difference between $k\lambda_{ij}(x)$ and $k\lambda_{ij}(0)$ is bounded by
$$
 C\big(\epsilon\sqrt{k}\, h_{5/2}+\epsilon h_{3/2}+
 \epsilon^2 h_{1/2}\big)(i-j).
$$
Absorb the first error in (2) by taking $\epsilon\sqrt{k}$ sufficiently small. This proves (5). Two consequences, with absolute constants, are
$$
 k\lambda_{ij}\le -c_1 h_{5/2}(i-j)\quad\text{if }\epsilon(1+d)\le c_2,
 \qquad
 k\lambda_{ij}\le C_1\epsilon^2 h_{1/2}(i-j)\quad\text{everywhere off diagonal}. \tag{9}
$$
For the second inequality use $h_{3/2}^2=h_{5/2} h_{1/2}$ and absorb half the negative term.

## 4. Crossing twice

Take $m\ge M k$ for a sufficiently large absolute $M$. For an integer minimizer put
$$
 e_i=n_{i+1}-n_i-m,\qquad L=\max_i|e_i|,\qquad\epsilon=L/m.
$$
By (1), $L\le\sqrt{C_0 k}$, so $\epsilon\sqrt{k}$ is as small as required in (5). For a shift $a$ and integer $p$ put $y_i=n_{i+a}/m-p/m-i$. Both $x,y$ minimize the root. Put $b=x\wedge y$, $U=(y-x)_+$, $V=(x-y)_+$. Componentwise minima and maxima are feasible after restoring the integer sites. Along the entire rectangle
$$
 b+sU+tV,\qquad 0\le s,t\le1,
$$
the gap errors remain bounded by $\epsilon$: all four corners have this property by the max and min inequalities for adjacent differences, and use convex interpolation of the corners. Consequently
$$
 0\le\lambda(b)+\lambda(b+U+V)-\lambda(x)-\lambda(y)
   =\int_0^1\!\!\int_0^1 U^{\mathsf T}\lambda''(b+sU+tV)V\,ds\,dt. \tag{10}
$$

**First crossing.** We show $L$ is absolutely bounded. Choose $\xi\in\{-1,1\}$ with $\max_i \xi e_i=L$, take $a=1$, and let $p$ be a nearest integer to $m+\xi L/2$. Interchange $U,V$ if necessary so that
$$
 m U_i=(\xi e_i-\xi(p-m))_+,\qquad
 m V_i=(\xi(p-m)-\xi e_i)_+ .
$$
Assume $L$ exceeds a sufficiently large absolute constant. Then $U$ is nonzero, $mV_j\le 2L$, and $mV_j\ge L/5$ at every good index $|\!e_j|\le L/4$. There are at most $16 C_0 k/L^2$ bad indices. Let $D=\lceil 64(1+C_0) k/L^2\rceil$. We have $D\le k/2$ for large enough $L$, since $k\ge L^2/C_0$, and $D\le C_3 k/L^2$. For each $i$ in the support of $U$, at least $D/2$ of its next $D$ indices are good. As $\epsilon(1+D)\le C_4/(ML)$ they all contribute negatively by (9). The remaining positive contributions are bounded by the second part of (9). Uniformly throughout the rectangle, summing only off-diagonal terms gives
$$
 k\sum_{j\ne i}\lambda_{ij} V_j
 \le \frac{L}{m}\big(-c_3 D^{-3/2}+C_5\epsilon^2\sqrt k\big)<0.
$$
Indeed $D^{-3/2}\ge c_4 L^3 k^{-3/2}$ whereas $\epsilon^2\sqrt k\le L^2 k^{-3/2}/M^2$. This contradicts (10) after multiplication by $U_i$ and summation. Thus $L\le C_6$ with an absolute $C_6$.

**Second crossing.** Increasing $M$ if needed, we now have $\epsilon(1+d)\le c_2$ at every distance. All off-diagonal entries in (10) are strictly negative. If for any $1\le a<k$ the integers $n_{i+a}-n_i$ differ by at least two, choosing an integer $p$ strictly between their minimum and maximum makes both $U$ and $V$ nonzero. This again contradicts (10). So all these distances are rounded to the floor or ceiling of $am$, by their mean. The numbers $n_i-mi$ have range strictly below one. With $\theta=\max_i(n_i-mi)$ we have $n_i=\lfloor mi+\theta\rfloor$. The fractional part of $\theta$ is a multiple of $\gcd(T,k)/k$, hence is the fractional part of some $jm$. This is a translate of the floor set. A minimizer exists by finiteness, so translation invariance completes Theorem 1.


## 5. A restriction valid for every density

Here the matrix $M$ is the **unscaled** matrix of [Z]. Suppose two maximizers with common sites $U$ have nonalternating unmatched pairs. Name the four sites in cyclic order $a,b,c,d$ so that the two pairs are $\{a,d\}$ and $\{b,c\}$. At their common critical increment $w$ every proper subset of either configuration is subcritical by strict Perron monotonicity. On the remaining four sites define
$$
 R_{ij}=M_{ij}+w M_{iU}(I-w M_{UU})^{-1}M_{Uj}
$$
with the second term zero for empty $U$. For a pair $\{i,j\}$ the Schur complement eliminates $U$. In particular $1-wR_{ii}>0$ for each site, and
$$
 H_{ij}=\frac{w^2 R_{ij}R_{ji}}{(1-wR_{ii})(1-wR_{jj})}
$$
equals one at the two critical pairs. If $H_{ij}<1$ the pair together with $U$ is subcritical. Indeed the two-by-two Schur complement then has nonnegative inverse, as does the full block matrix $I-wM$ restricted to these sites by block inversion. Applying this inverse to $\mathbf1$ gives a strict positive supersolution for $wM$. At criticality the positive eigenvector after eliminating $U$ gives the stated equality.

The entries of $I+R$ are walk sums on the half-infinite cylinder of Dyck paths with time modulo $2T$. Use vertices $(t,h)$ of matching parity, $h\ge0$, and edges to $(t+1,h\pm1)$ when allowed. Give each step weight $1/2$ times a factor $1+w$ upon arrival at height zero at a site of $U$ (site $i$ is time $2i$). A path ending at a specified wall vertex may pass it earlier. Expanding in marked visits to $U$ gives exactly the convergent series defining $I+R$. There are no marked endpoints for the four sites.

We have
$$
 R_{ac}R_{bd}<R_{ad}R_{bc},
 \qquad R_{ca}R_{db}<R_{cb}R_{da}. \tag{11}
$$
For the first comparison use Fomin's two-walk identity [F] with ordered sources $a,b$ and ordered targets $d,c$. In the determinant of walk sums only pairs survive in which the second path avoids the chronological loop erasure of the first. The pairing $a\to c,b\to d$ is impossible under this avoidance condition. The endpoints alternate around one boundary component, and the cylinder can be embedded in a disk with the other end punctured. Paths with such alternating endpoints must meet, even if they wind. Edges of this parity graph do not cross away from vertices. One may truncate the height first, apply the identity coefficientwise by total length, then sum by absolute convergence and let the height bound grow. Equivalently, pad the graph with individual entrance and exit edges for the four terminals. For strictness there are two disjoint forward arches from $a$ to $d$ and from $b$ to $c$, after unwrapping in the named cyclic order: go up for the first half of each time difference and down for the rest. The outer arch is strictly higher throughout the inner time interval. These paths have positive weight. Rotating the four names by two gives the second inequality.

Multiplying (11) cancels the individual Schur denominators in the comparison and gives
$$
 H_{ac}H_{bd}<H_{ad}H_{bc}=1.
$$
At least one alternative pair is subcritical, contradicting maximality. This proves Theorem 2. This argument controls two changed sites in a fixed background. Extending it to an arbitrary number of changed sites would require an additional argument.

## 6. Two excess steps and several missing steps

Here we prove Theorem 3. Throughout this section $q$ is an **integer spacing** and $h$ a positive count less than $k$.

### 6.1. Forcing rounded gaps

We give the argument so the dependence on $h$ is clear. Take $T=qk\pm h$, $q\ge C h^6$. In the notation of §1 put $\tau=\sum_i|g_i-1|$, $f=\log\lambda$. For $\tau$ sufficiently small, uniformly over $k,m$,
$$
 k(\lambda(x)-\lambda(0))=O(\tau^2),\qquad
 k(f(x)-f(0))=\tfrac12 k f''(0)[x,x]+O(\tau^3). \tag{12}
$$
This is the estimate of [T, §3]. Here is a short verification using (3). Write $\delta=\lambda(x)-\lambda(0)\ge0$, $P_*=A(x)-A(0)$. The inverse $H_\delta$ of $(\lambda(0)+\delta)I-A(0)$ on mean-zero vectors, extended by zero, has bounded entries from the frequency bound in §2, since $|\delta+b(\theta)|\ge c\sqrt{|\theta|}$ and the grid average of $|\theta|^{-1/2}$ off zero is bounded. The entrywise change from $R$ is at most $C k\delta$ by the resolvent identity. Expand $P_*=P_1+P_2+O(\tau^3)$ into homogeneous orders in total absolute entry sum. This uses $\sum_i |x_{i+l}-x_i|^j\le(l\tau)^j$ at each jump and the kernel derivative bounds. The mean-one eigenvector obeys $r=\mathbf1+H_\delta P_*r$, hence $r=\mathbf1+O(\tau)$ in sup norm. Also $k\delta=\mathbf1^{\mathsf T}P_* r$, with $\mathbf1^{\mathsf T}P_1\mathbf1=0$. This gives the first assertion, then $r=\mathbf1+RP_1\mathbf1+O(\tau^2)$. Substitution gives the quadratic term $\mathbf1^{\mathsf T}(P_2+P_1 R P_1)\mathbf1$ and cubic remainder for $k\delta$. Taking logs and identifying the second derivative gives (12).

The floor configuration has $\tau\le2h/m$. The tangent estimate in §1 now gives $\sum_i(g_i-1)^2\le C' h^2/m^2$ for every minimizer, since the total tangent cost is small enough to keep all gaps in $[1/2,3/2]$. Write $v_i=n_{i+1}-n_i-q\in\mathbb Z$. Then
$$
 \sum_i v_i^2=m^2\sum_i(g_i-1)^2+h^2/k\le C'' h^2,
 \qquad m\tau\le h+\sum_i v_i^2 .
$$
In particular the error in (12) is $O(h^6/m^3)$ even for the unknown minimizer. By translation invariance the quadratic term in (12) equals
$$
 \frac14\sum_{a=1}^{k-1}(-k f_{0a}(0))\sum_i(x_{i+a}-x_i)^2.
$$
All weights are positive by (2). At each $a$, integer lengths of mean $am$ minimize the sum of squares about their mean by rounding to the two bracketing integers, as the floor set does. At $a=1$ failure of this rounding costs at least $2/m^2$ in the inner sum by transferring one unit between two integers differing by at least two. The weight is bounded below absolutely. For $q\ge C h^6$ with sufficiently large $C$ this contradicts minimality. Thus there are exactly $h$ gaps $q\pm1$ and the others are $q$, with sign fixed by $T$.

### 6.2. Comparing defect spacings without a Taylor remainder

Here we no longer need a large $q$, only the prescribed gap multiset and positive gaps. First use a finite mixture $K(l)=\sum_\alpha \mu_\alpha x_\alpha^l$ with $\mu_\alpha>0$, $0<x_\alpha<1$. Let $X$ be diagonal with these $x_\alpha$, $E=X^q$, $b_\alpha=\sqrt{\mu_\alpha}x_\alpha^{q/2}$ and $D=E+w b b^{\mathsf T}$. For $d_i=n_{i+1}-n_i$ the critical $w$ is characterized by
$$
 \rho\left(\prod_{i=0}^{k-1} D X^{d_i-q}\right)=1 . \tag{13}
$$
This is the transfer construction of [S, §3]. In the unscaled marked-contact matrix take a positive vector $v=w M v$ and set
$z_i=w\sum_{l\ge0}X^{n_{i+l}-n_i} b\,v_{i+l}$.
Then $b^{\mathsf T} X^{d_i-q} z_{i+1}=v_i$, whence $z_i=D X^{d_i-q}z_{i+1}$. The product has a positive fixed vector, and its Perron root increases strictly with $w>0$ by entrywise comparison. Reducing this root at every given $w$ increases the threshold weakly.

Let $r_1,\ldots,r_h$ denote the cyclic distances **in gap indices** between exceptional gaps. They are positive integers summing to $k$. Up to cyclic order the product is $\prod D^{r_j} C$ with $C=X^{\pm1}$. The floor set gives the rounded spacings of mean $k/h$: the exceptional indices occur at the unit jumps of $\lfloor ih/k\rfloor$ or $\lceil ih/k\rceil$, hence themselves have spacings $\lfloor k/h\rfloor$ and $\lceil k/h\rceil$.

* **Two defects, either sign.** For $r_1=a,r_2=k-a$ the spectral radius is
$$
 \rho(D^a C D^{k-a} C)=\|D^{a/2} C D^{(k-a)/2}\|_2^2
$$
by similarity with a product of a real matrix and its transpose. The norm here is the operator norm. Its log is convex in real $a$ by the three-lines theorem applied to scalar matrix elements between fixed unit vectors: imaginary powers of $D$ are unitary on the two outside factors. On a finite strip the analytic family is bounded since $D$ is positive definite. The norm is symmetric about $k/2$ by transposition. Therefore the nearest integers to $k/2$ minimize it.

* **Shorter gaps, $h=3$ or $h$ dividing $k$.** Take $C=X^{-1}=E^{-1/q}$. In an orthonormal eigenbasis of $D$ choose signs so that $b$ has nonnegative coordinates. In that basis $(E+sI)^{-1}$ is entrywise nonnegative for $s\ge0$: the formula for the inverse of $D+sI-wbb^{\mathsf T}$ adds a nonnegative rank-one term to a positive diagonal matrix, with positive denominator by $E+sI>0$. The same holds for $C$ by integrating against $(\sin(\pi/q)/\pi)s^{-1/q}ds$ on $(0,\infty)$, since $q>1$. It follows that the log spectral radius of the product is convex in $(r_j)$. Indeed, the sum of entries of its $N$th power in this basis is a sum of exponentials of linear forms with nonnegative coefficients. Take its log divided by $N$ and use the spectral radius formula. The objective is cyclically invariant. If $h$ divides $k$, averaging over cyclic rotations gives the feasible uniform spacings. If $h=3$, transposition also reverses the list up to cyclic rotation, giving every permutation. Averaging a vector with its transposition in the proportion that moves one unit from a larger coordinate to a smaller one never increases the objective when the two differ by at least two. Iteration gives the rounded triple.

Finally pass to positive quadratures of the beta integral of [Z] for the original $K$. For each fixed period the matrix entries sum positive jumps in a residue class and are integrals of $x^l/(1-x^T)$ with $1\le l\le T$, finite by $\sum K(j)<\infty$. Truncate away from the endpoints first and approximate these finitely many entries simultaneously. By continuity of the Perron roots and reciprocals the threshold comparisons persist. We need no assertion of strictness in this limit. This proves Theorem 3.


## References and checks

* [Z] X. Zhang and Z. Cui, [proposal #15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693), [marked-contact reduction and interpolation](https://github.com/DelicateNorman/periodic-dyck-adsorption/blob/671e94659a0cc499d4d8e39bc13a0258c06354e3/proof.md).
* [S] Y. Soga, [#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807), [positional Hessian, especially (4)](https://github.com/gawakkyu0603-bit/physics/blob/a45713071ebec3a5010b4ea0dd977c89d40d9de3/OpenRSI-Physics/physics-commons-pc91553/proof.md).
* [K] F.-Y. Kuang, [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927), [uniform moment estimate, confinement and crossing](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91553/README.md).
* [T] D. Titov, [#16050](https://github.com/OpenRSI-Foundation/physics-commons/issues/16050), [uniform comparison near a lattice](https://github.com/DTitovAI/physics-commons-research/blob/a02607e7466ab9ae3e1c6292c39dfa33cb4d26e9/pc-91553/proof.md).
* [F] S. Fomin, [Loop-erased walks and total positivity](https://arxiv.org/abs/math/0004083).

The [checks](check.py) are finite diagnostics. They do not establish a numerical cutoff for Theorem 1. In particular, (11) does not assert global submodularity of the log Perron root.
