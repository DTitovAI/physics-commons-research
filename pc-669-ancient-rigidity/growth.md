# A growth gap for infinite-mass ancient solutions

This extends the [one-slice theorem](proof.md). Use its notation. All logarithms are natural unless stated otherwise.

**Growth theorem.** Let $f$ satisfy the unmodified assumptions of PC-669 and have a nonzero slice at time $b_0$. Write $m(r)=\int_{|v|\le r}f(b_0,v)\,dv$. If
$$
 \log(2+m(r))=o(\sqrt{\log r}) \qquad (r\to\infty), \tag{G}
$$
then $f$ is a stationary Maxwellian. This condition does not suppose the mass is finite. It permits, for instance, any fixed power of $\log(2+r)$ as a bound on accumulated mass. Equivalently any non-Maxwellian ancient solution must have strictly positive limsup of the quotient at **each** nonzero slice. The hypothesis in PC-669 only gives $m(r)=o(r)$ directly, so this intermediate argument alone leaves a gap. See the later [proposed classification](rigidity.md).

Translate the specified time to zero temporarily. It suffices to exclude infinite mass on that slice, since the one-slice theorem applies on the full original interval. Suppose the mass is infinite. Below $R=2^k$ with $k$ a large integer, $N=R^6$, $\lambda=1/20$,
$$
 T=R^3\exp(-\lambda\sqrt k).
$$
Use $P$ to denote positive upper factors of size $\exp(o(\sqrt k))$ which can grow at each use. Only fixed finite sums, powers and products of such bounds are needed, including any fixed power of $k$. All estimates are on $[-T,0]$ unless specified.

## 1. A much larger cutoff

Write $U_N(t)=\int f(t,v)(1+|v|^2/N^2)^{-1/2}\,dv$. By (G), $U_N(0)\le P$. Indeed sum over the dyadic annuli beyond $N$, bounding the mass at radius $2^{6k+j+1}$ by $\exp(\epsilon_k\sqrt{6k+j+1})$ with $\epsilon_k\to0$, against $2^{-j}$. On intervals of local boundedness of the weighted mass we have
$$
 |U_N'|\le C N^{-2} U_N^{5/3}+C N^{-3} U_N^2 . \tag{12a}
$$
In (1) of the main proof, for the weight $q_N$ the Hessian costs $C N/(N+|v|)^3$. The gradient difference divided by $|z|$ costs the sum of two such bounds at $v,w$ by the mean-value bound for nearby points and the gradient estimate $CN/(N+|v|)^2$ for separated points. For $N+|v|\asymp d\ge N$ the local mass up to $4d$ is at most $C(d/N) U_N$. The potential is bounded by $C[(dU_N/N)^{2/3}+U_N/N]$ by (2) and the tail. Multiplying and summing over dyadic $d$ proves (12a). The calculation applies first after cutting the weight off at a much larger radius with the same derivative bounds. Passing in the integrated identity is justified by the geometric majorant and local boundedness. This gives absolute continuity as well.

By Section 2 of the main proof such boundedness is automatic on compact subintervals of the nonzero time component. Inequality (12a) prevents doubling of $U_N(0)$ over the indicated past window for large $k$. Here $U_N(0)$ is bounded below by a positive constant. The same derivative bound with the right side expressed in $U_N$ holds for a unit cutoff at scale $N$. The latter integral stays positive throughout the window by $T P/N^2=o(1)$, excluding a zero endpoint by continuity. Consequently
$$
 \sup U_N\le P,\qquad \int_{-T}^0 D_{\chi_N}\,dt\le P, \tag{13a}
$$
where $\chi_N$ equals one on $B_N$ and vanishes outside $B_{2N}$. For the second bound use (12) of the main proof. On $B_{2N}$ the convolutions of $f$ with $|z|^{-1}$ and $|z|^{-2}$ are bounded by $P$ by the same splitting. The integrals on $B_{2N}$ of $H=f(1-\log f)$ are at most $P$ by cutting at $N^{-12}$. Thus entropy endpoints cost $P$ and boundary errors including the cross-term difference cost at most $P T/N$. There is no global time-uniform weighted mass assumption. Set $D_N=D_{\chi_N}$.

For any fixed smooth compact test at scale $R$ the variation of its integral against $f$ is
$$
 \le P\sqrt{T/R^3}+P T/(RN^2)+P T/(R^2N)=o(k^{-a})\quad\text{for every fixed }a. \tag{14}
$$
To see this use (1) with a smooth relative cutoff $\zeta(z)$ equal to one up to $N/4$ and zero beyond $N/2$. On near pairs integrate by parts to use the gradient difference test with the exact log gradients as in (4), since $f e=\nabla f$ and both variables lie in $B_N$ wherever the test is active. Derivatives on $\zeta$ give $P/(RN^2)$ per unit time. On far pairs the Hessian term costs $P/(R^2N)$ and the drift term $P/(RN^2)$ per unit time. These last two costs are smaller after integration than the first term in (14). Cauchy–Schwarz gives the first term using (13a).

## 2. Occupied shells control the entropy flux

Call $k$ occupied if $m(2R)-m(R)\ge k^{-2}$. There must be infinitely many such indices, as the other increments are summable. For each sufficiently large occupied index there are two groups separated on scale $R$, one in $B_{R/4}$ with mass bounded below independently of $k$, and one carrying at least $c k^{-2}$ in a ball of radius $R/10$ about a point of the shell. More precisely choose two fixed smooth weights at these scales using a finite cover of the shell and a central cutoff. They have those lower bounds all through the window by (14), after decreasing $c$. Their barycentres are separated by at least $R/2$.

At almost every time, apply the rotation estimate (6) on $B_{8R}$ with $h=f$, using $D_N$ and replacing any mass upper bounds by $P$. Subtract at the two centres and denote the orthogonal projection perpendicular to their joining line by $\Pi$. With $A(t)=1+\sqrt{R^3 D_N(t)}$ this gives
$$
 \int_{B_{8R}} |\Pi\nabla f|\le P A(t)/R. \tag{15}
$$
For any $w$, the planar divergence of the unit radial vector in the transverse plane through $w$ is the reciprocal transverse distance (there is no point mass). Integrating against $f$ times a cutoff on $B_{4R}$ therefore gives
$$
 \int_{B_{2R}}\frac{f(v)}{|v-w|}\,dv\le P A(t)/R.
$$
Indeed the three-dimensional reciprocal is bounded above by the transverse reciprocal. A cutoff gradient costs $P/R$. Multiplying the integrand by $(1+|\log f|)^2$ costs only a factor $P$, by splitting at $R^{-12}$ and using the uniformly $O(R^2)$ integral of the reciprocal on this ball. Hence
$$
 B(t)=\int_{B_{2R}}\int_{\mathbb R^3}
  \frac{f(v)(1+|\log f(v)|)^2 f(w)}{|v-w|}\,dw\,dv
 \le P A(t)/R, \qquad
 \int_{-T}^0 B(t)dt\le P R^2 e^{-\lambda\sqrt k/2}. \tag{16}
$$
Outside $B_N$ for $w$ use $P/N$ for the potential. In time use $\int A\le T+R^{3/2}\sqrt{T\int D_N}$. This step exploits dissipation on **two transverse directions** even at times where the axial derivative could be large.
Let $\phi=\chi^2$ equal one on $B_{R/4}$ and vanish outside $B_{R/2}$, with the usual derivative bounds. The entropy balance gives
$$
 \int\phi H(0)\ \ge\ \int\phi H(s)-o(1) \qquad(-T\le s\le0). \tag{17}
$$
Here are details about the drift, which would give too large an error by an absolute bound on $b*f$. Keep the nonnegative $D_\chi$ in (12) of the main proof and bound the Hessian and cross-term errors by $C B(t)/R^2$. In $2\iint H f_* b\cdot\nabla\phi$ use the relative cutoff $\zeta$ of (14). Far pairs cost $P/(RN^2)$. On near pairs integrate $(\operatorname{div}_v-\operatorname{div}_w)K$ by parts exactly as in Section 8 of the main proof. The remaining term involving $f_*\nabla f$ integrates onto the smooth factors and the drift with $ff_*$ symmetrizes. This costs at most $C B(t)/R^2+P/(RN^2)$. The term with $H f_*(e-e_*)$ costs at most $C\sqrt{D_N B(t)}/R$ without a cutoff commutator, since **the larger** $\chi_N$ equals one on both variables. By (13a) and (16) these absolute errors integrate to $o(1)$, proving (17).

## 3. Entropy at an earlier time and gaps between shells

At some time $s$ we have $D_N(s)\le 2P/T$ by (13a), so $A(s)\le P e^{\lambda\sqrt k/2}$. The tilt argument of Section 4 of the main proof now yields
$$
 \int_{B_{2R}}|\nabla f(s)|\le P A(s)^3/R .
$$
To track the power, (15) bounds the mass of a strip of relative half-width $d$ inside the first cutoff by $P d A(s)$. Taking $d=(P' A(s))^{-1}$ for a sufficiently large subexponential $P'$ leaves at least half the first weighted mass outside the strip. The tilt shifts its centre transversely by at least $R/(P'' A(s)^2)$. Subtracting again in (6) thus costs two further powers of $A(s)$. No inverse powers of a tail mass smaller than $c k^{-2}$ are used.

The $W^{1,1}$ Sobolev estimate with cutoff gives $\|f(s)\|_{L^{3/2}(B_{R/2})}\le P e^{3\lambda\sqrt k/2}/R$. Let $M_t=\int\phi f(t)$. It is bounded below by a positive constant. By Jensen's inequality for $\log\sqrt f$ against $\phi f/M_s$,
$$
 \int\phi H(s)\ge M_s\{3\log R-(9\lambda/2)\sqrt k-o(\sqrt k)\}.
$$
At the final slice put $l=\lceil\sqrt k\rceil$. Split at radius $2^{k-l}$ where $\phi=1$ and use that the entropy of mass $b$ in volume $V$ is at most $b(1+\log(V/b))$. This applies to the outer part with measure $\phi\,dv$ as well. Since $-b\log b\le1/e$,
$$
 \int\phi H(0)\le M_0(3\log R+C)-3 l\log(2)\,m(2^{k-l})+2/e.
$$
By (14), $(M_s-M_0)\log R=o(1)$. Comparing with (17), and using $9\lambda/2=9/40<3\log(2)/2$, gives for every sufficiently large occupied index
$$
 m(2^{k-1})\ge M_0\ge 2 m(2^{k-\lceil\sqrt{k}\rceil}). \tag{18}
$$

For **any** large integer $k$ choose the next occupied $j\ge k$. The mass at $2^j$ exceeds the mass at $2^k$ by at most $\sum_{i=k}^{j-1}i^{-2}=O(1/k)$. Since $j-\lceil\sqrt j\rceil$ is nondecreasing, (18) at $j$ implies
$$
 m(2^k)\ge \tfrac32 m(2^{k-\lceil\sqrt k\rceil})
$$
for all sufficiently large $k$, even in long empty stretches. Iterating down to $k/2$ takes at least $k/(2\lceil\sqrt k\rceil)$ steps. The resulting exponential lower growth in $\sqrt k$ contradicts (G). This proves the growth theorem.

**Limitation.** Growth like $m(r)\asymp r^p$ with $0<p<1$ is compatible with the weighted integral at a single slice. The estimates in this argument use subexponential factors in $\sqrt k$ to control transfers across the larger cutoff and the angular dissipation. They do not classify that remaining class.
