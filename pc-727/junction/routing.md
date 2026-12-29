# Transport of the wake through the two stagnation points

Partial result for [PC-727](https://openrsi.foundation/openrsi-physics/#commons/p/PC-727). All statements are necessary conditions on an escaping profile in the [damped construction](../followup/uniform.md). We make no existence assumption about such profiles other than for the purpose of testing them. In particular the topology is imposed on the **limiting** field. The approximate fields need not have exactly two critical points.

## 1. Assumptions

Take the single downstream profile and both scale gaps of [the incoming wake note, §1](../advance/wake.md), at $t=s_k$. In the following $z=(x,y)$, $\epsilon=\nu/s_k$, $h=\sqrt{\epsilon}$ and $q=s_k/R_k\to0$. The stream is zero on the shrinking body. Use the signs
$$
\nabla\psi_k=Jv_k=(-v_{k,2},v_{k,1}),\qquad
\Delta\psi_k=-\omega_k,\qquad
v_k\cdot\nabla\omega_k=\epsilon(\Delta\omega_k-q^2\omega_k).
\tag{1}
$$
The limit is $(V,\Psi)$. We use these consequences of the preceding proofs.

* On compact sets off zero, $v_k\to V$ uniformly and $\omega_k$ is bounded uniformly. Indeed (5) and the circle argument of the wake note, applied at a small fixed fraction of the pair scale, give the curl bound by the exterior maximum principle. Then local div-curl compactness gives uniform velocity convergence. In particular $\psi_k\to\Psi$ locally in $C^1$ there.
* Where $\Psi\ne0$, (U8) gives local strong $L^2$ convergence of the curls by compactness. Off the body, this also gives strong $L^2$ convergence on compact sets whose intersection with the zero set has area zero, by the preceding bound and exhaustion.
* On compact subintervals of the incident axis $0<x<d$, the incoming curl in the coordinate $\psi_k/h$ has limit $\mathcal E\,G'_{T(x)}$ in the sense of (6) of the wake note, strongly on the whole transverse line with the indicated cutoff. Here $G_t(Y)=(4\pi t)^{-1/2}e^{-Y^2/(4t)}$, $T(x)=\int_0^x V_1(\xi,0)d\xi$, and $\mathcal E$ is the physical enstrophy of the no-slip limiting solution. It is positive.

Assume two reflected, bounded, simply connected lobes in the limit, strictly downstream of the body. On the upper lobe $\Psi<0$ and $\operatorname{curl}V=-m_0<0$. On the lower one the signs reverse. Outside them the flow is irrotational. In a neighborhood of the lobes the zero set has these five regular open edges, oriented by $V$.

| Edge | Direction |
|---|---|
| I | incoming from the body to the front point $F=(d,0)$ |
| U | upper outer arc from $F$ to the rear point $R$ |
| L | lower outer arc from $F$ to $R$ |
| C | common axis segment from $R$ back to $F$ |
| O | outgoing to the right of $R$ |

Assume the arcs are simple and rectifiable with nonvanishing speed in their interiors. At each vertex require all sufficiently small concentric circles to meet exactly four arcs transversally, with the cyclic order in this description and with no other zeros nearby. These hypotheses hold for the variational patches in [the geometry note](geometry.md). No lower bound on speed at a vertex is imposed.

Let the heat time of an oriented arc be $\int |V|\,d\ell$, with $\ell$ arclength. Write $S$ for the time of either outer arc and $H$ for that of C. Both are positive. Write $T=T(d)>0$ for the time on I. If $A$ denotes the area of **one** lobe in the coordinates $z$, then
$$
 S+H=m_0 A,\qquad M=m_0(S+H)=m_0^2 A .
\tag{2}
$$
The first equality is Stokes' formula on one lobe, with the upper boundary traversed clockwise. One may truncate at the vertices and use bounded speed.

Heat time and the transverse stream coordinate have a classical precedent in the Childress problem. See [Haynes and Vanneste, §3.2, (3.15)–(3.17)](https://arxiv.org/pdf/1401.6666). We need a limiting equation for a velocity-dependent vorticity with possible unequal displacements of the stream levels at two vertices.


## 2. A threshold at each vertex

Choose a fixed sufficiently small disk centered at F, disjoint from the body. On its boundary choose one fixed marked point inside each of the four sectors between the zeros of $\Psi$. For $|t|$ small and $k$ large, $\{\psi_k=t\}$ intersects the circle in exactly four points and the marked points retain their alternating signs relative to $t$. This follows from transversality and $C^1$ convergence on the circle. Use the closed disk for connectivity, with strict inequalities on the values of $\psi_k$.

Let $a_k$ be the supremum of levels at which the two positive marks can be joined in $\{\psi_k>t\}$ inside the disk. Define $b_k$ similarly at R. These numbers tend to zero. Indeed at every small fixed negative level there are paths joining the positive marks through the limiting vertex in $\{\Psi\ge0\}$, hence also in $\{\psi_k>t\}$ eventually. At a fixed positive level the two negative marks can be joined by the same argument. The alternating endpoints rule out simultaneous connections of opposite signs by planar separation.

For a regular level with four transverse boundary intersections the level curves inside are two disjoint proper arcs and possibly closed curves. The two pairings of consecutive boundary intersections separate opposite pairs of marks. In either pairing the two marks left in the central component are joined on their sign side. Interior closed curves do not alter this fact, since their interiors miss the boundary. One can also argue by removing the interior Jordan curves one by one, using regular collars around them. There are finitely many components for a regular compact level transverse to the boundary. The superlevel connectivity property is decreasing in $t$. Consequently the directed connections are

| Vertex | Above threshold | Below threshold |
|---|---|---|
| F | I to U, C to L | I to L, C to U |
| R | U to O, L to C | L to O, U to C |

For instance on the incoming segment positive stream is above the axis. Above the front threshold the two positive boundary sectors are disconnected in the superlevel, so the arc at the upper left sector turns from I into U. The exceptional critical values have measure zero by Sard's theorem.

The thresholds work for every smaller **fixed** disk, for $k$ sufficiently large depending on the two disks. In the intervening closed annulus all near-zero levels consist of four graphs over the radius for large $k$, by transversality on the whole compact annulus. The four sectors between these graphs attach to the corresponding sectors on the two circles. Thus they do not change either connectivity test. Both thresholds tend to zero, so equality of the tests in a fixed interval about zero suffices. We may send the disk radii to zero after $k\to\infty$.

## 3. Regular edges

Fix any $c_k=o(1)$ and use $Y=(\psi_k-c_k)/h$. After extraction define
$$
 \alpha=\lim (a_k-c_k)/h,\qquad \beta=\lim (b_k-c_k)/h
$$
in the extended line. Use overlapping graph charts on every regular arc. For example with first coordinate along a local axis and $v_{k,1}$ bounded away from zero in magnitude, $dz=h\,dx\,dY/|v_{k,1}|$. Extract weak-star limits of the bounded curls in these coordinates on compact parts of the arcs and bounded $Y$ intervals. The limiting measure for $dz/h$ there is $d\ell\,dY/|V|$. The charts agree because both the longitudinal transition functions and their longitudinal derivatives converge on compact strips, while $Y$ is unchanged. Equivalently use spatial cutoffs in the coarea formula, which defines the same limit on overlaps.

In (1) test by $h\chi(z)f(Y)$ after dividing by $\epsilon$, with smooth compactly supported factors and spatial support off the body. Integration by parts yields
$$
0=\int\omega_k\left\{
\frac{f}{h} v_k\cdot\nabla\chi
+\frac{\chi f''}{h}|v_k|^2
+2 f'\nabla\chi\cdot\nabla\psi_k
-\chi f'\omega_k+h f(\Delta\chi-q^2\chi)
\right\} dz .
\tag{3}
$$
On a regular edge the last three terms tend to zero by the strip width and bounded curl. The weak-star limit $w$ therefore satisfies
$$
\int w(f\,\partial_\ell\chi+|V|\chi f'')\,d\ell\,dY=0 .
$$
Spatial tests in graph charts give arbitrary local longitudinal tests. In the time coordinate $d\tau=|V|d\ell$ this is $\partial_\tau w=\partial_Y^2w$. Bounded solutions on the whole transverse line are heat convolutions $P_\tau w(0)$, with $P_t g=G_t*g$. Indeed pair with compact tests in $Y$ to obtain endpoint traces by the bounded time derivative of each pairing. The traces are bounded functions by duality. Testing backwards against the heat convolution of a test, truncating Gaussian tails, gives uniqueness and the formula. Thus there is a well-defined distributional trace even at the finite time corresponding to a vertex.


## 4. Passage through each vertex

Denote the trace of I at F by $I$ and the terminal trace of C by $C$. Write $U_0,L_0$ for outgoing traces at F and $U_1,L_1$ for their values at R. Let $C_0$ be the trace departing R. We claim
$$
\begin{aligned}
 U_0 &= {\bf1}_{Y>\alpha} I+{\bf1}_{Y<\alpha} C,\quad
 L_0 = {\bf1}_{Y<\alpha} I+{\bf1}_{Y>\alpha} C,\\
 U_1&=P_S U_0,\qquad L_1=P_S L_0,\\
 C_0&={\bf1}_{Y<\beta} U_1+{\bf1}_{Y>\beta} L_1,\qquad C=P_H C_0 .
\end{aligned}
\tag{4}
$$
Trace identities are almost everywhere. If $c_k/h\to d_0\in\mathbb R$, the incident trace is $\mathcal E G'_T(Y+d_0)$. If $|c_k/h|\to\infty$ it is zero, by the whole-line strong convergence in the wake note, first on each compact incoming interval and then by the heat trace.

Here are the estimates justifying (4). Use a radial cutoff $\chi$ equal to one on a vertex disk of radius $r$ and zero before radius $2r$, with derivatives bounded by $C_j r^{-j}$. First take $f$ supported compactly on the side $Y>\alpha$ at F. For all large $k$ choose a regular $t$ strictly between $a_k$ and $c_k+h\inf\operatorname{supp} f$. Restrict the test in (3) to the component of $\{\psi_k>t\}$ in the disk of radius $2r$ incident on one chosen positive boundary sector. This is legitimate by extending the test by zero. It vanishes near every internal boundary of the component and has spatial cutoff near the outer circle. On the transition annulus the support on the chosen side consists of strips on exactly the two corresponding arms by §2. Use a sublevel component for a test below the threshold. The same construction works at R.

The following bound holds independently of $c_k$ and of the topology inside the disk,
$$
\frac{1}{h}\int_{B_{2r}} |v_k|^2 |g(Y)|\,dz\le C r\|g\|_1 \qquad (0<r<r_0).
\tag{5}
$$
Integrate the divergence of $Q(\psi_k)\nabla\psi_k$, with $Q'=|g((\,\cdot-c_k)/h)|$ and $|Q|\le h\|g\|_1$. The boundary length and local curl bound suffice. This is the translated form of estimate (14) of the wake note.

In (3) all terms other than the first, in absolute value, are therefore bounded in sum by $C_f(r+r^2+h+hq^2r^2)$. For the first term take the regular-edge limit in the annulus. The integral of the longitudinal derivative of $\chi$ is $+1$ on the incoming and $-1$ on the outgoing arm. Its total variation is one on each for monotone radial $\chi$. Sending $r$ to zero gives equality of the two endpoint traces tested by $f$. Repeating for the other arms gives (4) off the thresholds. Bounded traces do not carry point masses. This argument avoids division by the vanishing velocity at the vertex and does not assume a local quadratic expansion of $\Psi$.


## 5. The circulation constraint inside the lobes

Write $U(\tau)=P_\tau U_0$, $L(\tau)=P_\tau L_0$ and $C(\tau)=P_\tau C_0$, with $C(H)=C$. Then
$$
\begin{aligned}
 \int_0^S U(\tau,Y)d\tau+\int_0^H C(\tau,Y)d\tau&=-M\qquad (Y<\min(\alpha,\beta)),\\
 \int_0^S L(\tau,Y)d\tau+\int_0^H C(\tau,Y)d\tau&=+M\qquad (Y>\max(\alpha,\beta)).
\end{aligned}
\tag{6}
$$
An empty range gives no information.

Indeed for a fixed compact interval in the first range, a regular level $t=c_k+hY$ joins the upper arc to the central arc in both vertex disks. The two arcs between the disks persist as graphs by $C^1$ convergence. The resulting component is a simple closed level curve. Its interior $D_{k,t}$ misses the body. On the curve $\partial_n\psi_k=|v_k|$ for the outer normal since this holds along the regular upper arc and the normal derivative is continuous and nonzero. Near the lower lobe in the second range the sign is negative.

Let $\Phi_k=p_k+|v_k|^2/2$ and $\nabla\psi_b=Jb$. Pair (U9) with $\nabla\psi_k$ and integrate on $D_{k,t}$. The flux of $J\nabla\Phi_k$ through its boundary vanishes, as does that of the constant $\nabla\psi_b$, and $\psi_k$ is constant there. Hence
$$
 \int_{D_{k,t}}(\nabla\omega_k\cdot\nabla\psi_k+q^2 |v_k|^2)\,dz=0,
 \qquad
 \int_{\partial D_{k,t}}\omega_k\partial_n\psi_k\,d\ell
 =-\int_{D_{k,t}}(\omega_k^2+q^2|v_k|^2)\,dz .
\tag{7}
$$
Only the outer level curve is needed. Closed curves in its interior and changes of sign of $\psi_k-t$ there do not enter the argument.

Uniformly for these regular levels the domains converge in area to the corresponding lobe. To see this, fix small vertex disks. Between them the curves converge uniformly as graphs. In the disks one may deform the connecting arcs to the limiting arcs with short endpoint adjustments, without affecting winding numbers outside the disks and the thin strips between graphs. Now shrink the disks. All domains lie in one compact set off zero. Local strong convergence of the curls there, or exhaustion by compact subsets off the limiting zero set using the uniform bound, proves convergence of the right hand side to $-M$.

Average the left hand side against a compact test $f(Y)dY$. On both regular arcs coarea gives the weak limit with weight $|V|d\ell=d\tau$. For example the absolute weight before passing to the limit is $h^{-1}|v_k|^2 |f(Y)|\,dz$. In the disks the integral is bounded by $C r\|f\|_1$ by (5) and the curl bound, even if one counts every level component there. This proves (6). Both expressions are continuous in $Y$ up to the endpoints of the indicated ranges by dominated convergence for the heat kernels at positive times.


## 6. Uniqueness, bounded displacements and exclusion of a common nonzero shift

After substitution in (4) write $C=K C+J I$ with positive integral operators $K,J$. For nonnegative $f$,
$$
 Kf+Jf=P_{S+H} f .
\tag{8}
$$
If at least one threshold is finite, $J1>0$ everywhere since $S,H>0$ and the Gaussian densities are strictly positive. Also $K^n1\downarrow0$. Indeed its limit $b_*$ satisfies $b_*=K b_*$ by dominated convergence. Put $P=P_{S+H}$. The defect $P b_*-b_*=J b_*$ is nonnegative. If positive on a set of positive measure, the sum of its first $n$ heat convolutions diverges at every point as $n\to\infty$ by the lower bound of order $j^{-1/2}$ of the $j$-th kernel on a bounded interval. Yet this sum telescopes to $P^n b_*-b_*\le1$. Thus $P b_*=b_*$ almost everywhere. Such a bounded function is constant, since $P^n b_*=b_*$ and $\|\partial_Y P^n b_*\|_\infty\le C n^{-1/2}$. The strict killing $J1>0$ forces that constant to be zero. These arguments prove uniqueness and convergence of $\sum_{j=0}^{n-1}K^j JI$ to $C$ by bounding the remainder by $\|C\|_\infty K^n1$. The partial sums themselves are bounded by $\|I\|_\infty$ by (8).

**Both displacements are bounded on the scale $h$.** If $\min(a_k,b_k)/h$ tends to $-\infty$ on a subsequence, center at $c_k=\min(a_k,b_k)$. At least one threshold is zero after extraction and the other is nonnegative, possibly infinite. Now $I=0$ and uniqueness forces all four internal traces to vanish. This contradicts the first equation of (6) on $Y<0$. Centering at the maximum excludes escape to $+\infty$ by the second equation. In particular with the original centering $c_k=0$ we can always take finite limits $\alpha,\beta$.

**A common finite limit must be zero.** Suppose $a_k/h,b_k/h\to d_0$ and use $c_k=d_0 h$, so both new thresholds are zero. If $d_0>0$, the sum of incident values at opposite arguments is
$$
 j(y)=\mathcal E [G'_T(d_0+y)+G'_T(d_0-y)],\quad
 \int_0^y j(s)\,ds=\mathcal E[G_T(d_0+y)-G_T(d_0-y)]<0 \quad(y>0).
$$
By integration by parts,
$\int_0^\infty G_S(x+y)j(y)\,dy<0$ for every $x\ge0$.
At zero thresholds, the sum $C_0(x)+C_0(-x)$ at $x>0$ is
$$
 \int_0^\infty G_S(x-y)[C(y)+C(-y)]\,dy
 +\int_0^\infty G_S(x+y)j(y)\,dy .
$$
Return propagation of this even sum uses the positive kernel $G_H(x-y)+G_H(x+y)$. Iteration from zero and (8) give $C(x)+C(-x)<0$ and the even sum is strictly negative along the return for positive times. At $Y=0$ the sum $U(\tau,0)+L(\tau,0)$ is also strictly negative for $\tau>0$ by the same integration by parts with $G_\tau(y)$ and the nonpositive return sum. But (6) at $Y=0$ by the two one-sided limits requires the two integrated means to sum to zero. This is impossible. For $d_0<0$ reverse all inequalities.

Thus a subsequence on which $(a_k-b_k)/h\to0$ must have both displacements tending to zero in the original coordinates. Reflection symmetry of the **approximating** streams is one sufficient condition. In that case the axis is identically zero and joins the two sides of each disk. The sectors on opposite sides of the axis cannot connect for positive levels. For negative levels, approaching the axis from positive marks along a fixed regular part of the disk near its boundary is possible for large $k$ by transversality and oddness, and the axis then connects them. Equivalently odd reflection swaps positive connectivity at $t$ with negative connectivity at $-t$, so the threshold is exactly zero.


## 7. Quantitative lower bound at zero thresholds

If $\alpha=\beta=0$ and $c_k=0$, the incident data and the unique returning trace are odd. For $y>0$ put $f(y)=-I(y)=\mathcal E\,yG_T(y)/(2T)>0$. From the lower arc and the return,
$$
 C_0(x)=\int_0^\infty [G_S(x-y)C(y)+G_S(x+y) f(y)]\,dy,\quad
 C(x)=\int_0^\infty [G_H(x-y)-G_H(x+y)] C_0(y)\,dy \quad(x>0).
$$
The difference kernel is positive for $x,y>0$. Iteration starting at zero, justified by §6, gives $C\ge0$ on the positive half-line. At $Y=0$ the returning heat flow is zero. Taking $Y\downarrow0$ in the second relation of (6) gives
$$
\begin{aligned}
 M
 &=\int_0^S\!\int_0^\infty G_\tau(y)[C(y)+f(y)]\,dy\,d\tau\\
 &\ge\frac{\mathcal E}{4\pi}\int_0^S\frac{\sqrt{\tau/T}}{\tau+T}\,d\tau
 =\frac{\mathcal E}{2\pi}\left(\sqrt{S/T}-\arctan\sqrt{S/T}\right).
\end{aligned}
\tag{9}
$$
This lower bound uses only the first pass of the wake. There is no factor of two from the other lobe. In particular it is a bound on the vorticity **required inside** the patch. A maximum bound on what the incoming wake can supply has the opposite direction.

The [geometry and power argument](geometry.md) shows that (9) is impossible for the variational Sadovskii pair at every strictly positive downstream gap. The contradiction extends to equal limiting displacements by §6. Unequal thresholds are not covered by that comparison.

