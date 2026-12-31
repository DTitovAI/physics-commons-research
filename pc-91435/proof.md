# Three-bead corrections for pairwise coprime starts and a periodic escape test

**PC-91435. Partial result.** Use the piston, impact priority, and speed-corrected counts in the [statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/14165). A common scaling of the starting bead positions is immaterial. Up to the first hit the stationary beads are unchanged, and from there rescale space and time together.

**Theorem 1.** The correction vector converges whenever the positive distinct integers, after removing their common divisor, are pairwise coprime. This includes the case of **three odd entries**. In particular, in the original order,
$$
 \lim_{\epsilon\downarrow0} E(1,3,5;\epsilon)=(-221,-88,97)/385.
$$
Sections 2–3 give the rule for the limit. A second result in §4 treats a family with a nontrivial pair divisor and a third entry that need not remain integral under pair reduction.

[Zhang and Cui, pinned manuscript](https://github.com/DelicateNorman/heavy-piston-counts/blob/f9e5310a590b849829e0fab76c41a3aa5c0b8ea9/proof.pdf), hereafter ZC, prove the cases with no odd-over-odd pair and the case of relatively prime odd entries with an even integral third position, among other results. Their §10 specifically leaves $(1,3,5)$ open. For a pairwise coprime triple at most one entry is even, so only the all-odd case needs proof here. The difficulties are choosing one order after microscopic near ties and controlling the **later** changes of the averaged force. An initial order test alone is insufficient.

## 1. Variables, fast impulses and passage to an initial chamber

Write $a$ for the vector of starting positions, $D=|a|$, $d=a/D$. We use ZC §§2–5, including their exact angular unfolding. We recall the ingredients to specify the normalization. The unfolded coordinates run from zero to the speed-corrected counts, up to the endpoint convention of ZC. With $\theta\in[0,\pi]$, the piston-direction coordinate $h$ satisfies $(1+3\epsilon^2)^{-1}\le h^2\le1$. Put $du/d\theta=1/(\epsilon D h^2)$ with $u(0)=0$, $\tau=2\epsilon^2/(1+\epsilon^2)$. In fast time $X'=L$ between odd crossings, $X(0)=0$, $L(0)=a$. At an odd crossing of track $j$,
$$
 L_i\gets L_i-\tau L_j S(X_i)\quad(i\ne j),\qquad
 S(x)=x-2\lfloor(x+1)/2\rfloor,
$$
using incoming $+1$ and outgoing $-1$ at a coincidence. The crossing track keeps its unfolded slope. Even crossings need no update.

The compactness statement of ZC §2 gives subsequential uniform limits $Z(\theta)$ of $X-d\theta/\epsilon$ with $Z(0)=Z'(0)=0$, Lipschitz derivative in angle, $a\cdot Z=0$, and the limiting correction is $Z(\pi)$. For the oriented pair $i,j$ set
$$
 n_{ij}=a_j e_i-a_i e_j,\quad g_{ij}=\gcd(a_i,a_j),\qquad
 \phi_{ij}= n_{ij}\cdot Z/g_{ij}.
$$
Orient each pair once. By ZC §3, equations (9)–(10), away from the phase jumps
$$
 Z''+Z=D^{-2}\sum_{ij} g_{ij} n_{ij} c_{ij}. \tag{1}
$$
Here $c_{ij}$ is the nearest odd integer to $\phi_{ij}$ if both reduced entries are odd, and the nearest even integer otherwise. Indeed the averaged saw is $\phi_{ij}-c_{ij}$ and $\sum n_{ij} n_{ij}^{\top}=D^2 I-aa^\top$. At a transverse wall, continuity of $Z,Z'$ determines the next chamber. A terminal contact needs no continuation.

For bounded fast times put $W=\lim(X-au)/\tau$ and $V=\lim(L-a)/\tau$ off the crossings for the latter. These limits follow by the finite-history argument of ZC §4. In detail, on bounded fast intervals the exact system satisfies
$$
 |L-a|\le C\tau(1+u),\qquad |X-au|\le C\tau(1+u)^2 \tag{2}
$$
by counting crossings, also valid as long as $\theta$ is sufficiently small, with fixed $a$. The slopes stay bounded by the angular formulation. A finite sequence of odd event times and updates is rational in $\tau$. Each comparison thus has a fixed outcome for all sufficiently small positive $\tau$, with the prescribed priority on identities. The limiting $W$ is continuous piecewise linear with slope $V$, both starting at zero. Its impulse times are $u=h_0/a_j$ for positive odd $h_0$. Track $j$ gives $-a_j S(a_i u)$ to $V_i$ for every noncoincident $i$. For a coincident pair the two impulses together contribute $+n_{ij}$ if $i$ hits first and $-n_{ij}$ otherwise. This rule adds over the three pairs at a triple coincidence. A positive $n_{ij}\cdot W$ forces $i$ first and a negative one forces $j$ first. At zero use the finite-history comparison, not a freely chosen sign.

In each period $[2m,2m+2]$ the noncoincident impulses sum to zero by reflection about its center. There are $g_{ij}$ coincident pair events for an odd-over-odd pair and none otherwise.

**Departure test.** Suppose that from a finite period on, each coincident pair always has the same strict orientation, and in these orientations the total impulse $B$ per period satisfies $n_{ij}\cdot B>0$ for every such pair. Then all subsequential angular limits lie strictly in this initial chamber on a common $0<\theta<\eta$.

To verify this, at even fast times sufficiently far out, all the projected positions of $W$ are positive and the projected velocities of $V$ are positive and arbitrarily large, by summing the period impulses. Choose one such fixed even fast time, with velocities exceeding twice a bound on the variation in a period for the corresponding exact scaled velocities. The bound exists by (2), the finite crossing counts and $|S|\le1$. These inequalities transfer by finite-time convergence. Up to a sufficiently small fixed $\eta$, (2) bounds the deviations in positions and slopes uniformly by $O(\eta^2+\epsilon)$. Take $\eta$ small compared with the finite separations of distinct crossing times modulo two, including endpoints. In each period the event clusters are therefore the same. Positive projected positions throughout that period select the same pair orders, since the faster unfolded fraction reaches its scheduled odd multiple first. For a coincident pair the two one-sided saw values are within $O(\eta^2+\epsilon)$ of the required signs. For all other contributions the saw is continuous near the scheduled arguments. The total exact impulse in scaled velocity is therefore within $O_a(\eta^2+\epsilon)$ of $B$. All its indicated projections stay bounded below by a positive constant. Induction preserves the velocities and yields projected scaled positions bounded below by $c u^2$ for large $u$ through the short-angle range, including a partial last period. Since $\tau u^2\to 2\theta^2/D^2$ at fixed angle, strict departure follows. The test needs only the coincident pairs, as all other phases start strictly between jumps.
## 2. Selection at the repeated triple hit

Assume all entries odd and pairwise coprime. The only coincidences are triple hits at $2m+1$. In this and the next section use $i,j,k$ for the **values** of the three positions listed in impact order, with coordinates permuted accordingly. Put
$$
 F(x,y)=\sum_{0<h<y,\ h\ {\rm odd}} (y-h)S(xh/y),\qquad
 w_x=-\sum_{y\ne x} F(x,y).
$$
Here and below subscripts by value identify the corresponding track. Then $w=W(1)$ by integration of the noncoincident kicks. For order $(i,j,k)$ the impulse at the center is
$$
 B=(j+k,k-i,-i-j)=n_{ij}+n_{jk}+n_{ik}.
$$
Let $B_l$ be the impulse chosen at $2l+1$. Reflection of the noncentral kicks gives exactly
$$
 W(2m+1)=(2m+1)w+2\sum_{l=0}^{m-1}(m-l)B_l. \tag{3}
$$
Indeed each full period contributes displacement $2w$ from its noncentral impulses, with zero net velocity.

Take the actual first order, including the finite-history prescription in a tie. Its three projections of $w$ are nonnegative. Write $x=ij,\ y=jk,\ z=ik$ as pair labels and put $d_0=j-i-k$. The projections of its impulse divided by $D^2$ are
$$
 u_x=1+kd_0/D^2,\qquad u_y=1+id_0/D^2,\qquad u_z=1-jd_0/D^2. \tag{4}
$$
The last is strictly positive. At most one adjacent projection can be nonpositive. Indeed $u_x\le0$ requires $i>j$ and $k\ge(i^2+j^2)/(i-j)>i$. Reversing the order exchanges $x,y$ with the corresponding orientations reversed and negates $B$.

**Exclusion of equality for the first order.** If $u_x=0$, coprimality forces $i-j$ to divide 2. Thus $i=m+1,\ j=m-1,\ k=m^2+1$ with $m$ even, $m\ge2$. For $b=i,j$ we have $k\equiv b+2\bmod 2b$, giving
$$
 F(k,b)=-(b^2-1)/12,\qquad F(j,i)=(i^2-1)/12,
 \qquad F(j,k)=F(i,k)=m(m^2+2)/6.
$$
For the first two identities sum the saw values $2h/b-1$ and $1-2h/i$. For the last, with $x=i$ or $j$ and $y$ the other, the unwrapped sum is $x(k^2-1)/12$. For each odd $\ell<x$, crossing that odd level subtracts twice the sum of $(k-h)$ over odd $k\ell/x<h<k$. Since $k\ell/x=y\ell+2\ell/x$, this sum is $N(N+1)$ with $N=y(x-\ell)/2$. Summing over $\ell$ gives the stated value. Hence $w_k>0>w_j,w_i$ (use $F(i,j)=-(j^2-1)/12$). This excludes $k$ last.

For clarity the actual comparison of the two smaller tracks is
$$
 j w_i-i w_j
 = (i-j)m(m^2+2)/6 + [j(j^2-1)+i(i^2-1)]/12 >0.
$$
Thus the only possible first order of these values is $(k,i,j)$, whereas the zero cases require $(i,j,k)$ or $(k,j,i)$. Both are excluded.

**At most one switch in (3).** With positive projections the order is strict after the first hit by (3). If one projection is negative, call the offending adjacent pair $i,j$ by reversing the description if needed. The other two projections increase strictly until a switch. The offending projection, while the old order persists, is
$$
 (2m+1)n_{ij}\cdot w + m(m+1)n_{ij}\cdot B.
$$
It eventually becomes negative, and after its first nonpositive value all future differences are strictly negative if one continues this quadratic. At the actual switch its second difference becomes strictly negative again, since the new impulse is $B-2n_{ij}$. Under the new order $(j,i,k)$ all three oriented impulse projections are strictly positive by (4), as $k>i>j$. Both projections involving $k$ keep strictly increasing. These assertions also follow by taking the second difference of (3), $2B_m$ for $m\ge1$. In an exact tie the old order can persist for one more hit only. The reversed description uses negated positions and impulses in (3), and the same pair comparison with opposite signs, allowing either order at a tie. Thus the final strict order exists and the departure test applies.
## 3. No ambiguous later wall

Take the final order of §2, so $u_x,u_y,u_z>0$. Reversing the list and negating the solution of (1) if needed, suppose $k>i$. This is only a symmetry of the limiting equation after departure. All three phases start in $(0,2)$. Up to their first exits the solution is $B(1-\cos\theta)/D^2$. Each first upward crossing of phase $e$ at angle $\alpha_e$ adds
$$
 2 n_e (1-\cos(\theta-\alpha_e))/D^2,\qquad \theta\ge\alpha_e \tag{5}
$$
to $Z$. We show that this rule suffices up to $\pi$. To calculate the limit, advance with these formulas to the first new crossing and repeat, including every crossing before $\pi$. At most three additions are required.

Use half phases $p_e=\phi_e/2$, threshold 1, and $t=(1-\cos\theta)/2$. Before a crossing $p_e=u_e t$. In half-phase coordinates (5) contributes $C_{fe} f_e$ where
$$
 f_e=1-\cos(\theta-\alpha_e),\qquad C_{fe}=n_f\cdot n_e/D^2.
$$
In particular $C_{xy}=-ik/D^2$, $C_{xz}=jk/D^2$, $C_{yz}=ij/D^2$. Only $x,y$ interact adversely. All first hits occur after $\pi/2$ as the initial maximum $U$ is below 2. Indeed if $d_0>0$ then
$U=u_x\le 1+(\sqrt2-1)/2$ by maximizing $k(j-k)/(j^2+k^2)$. If $d_0<0$ then
$U=u_z\le1+(\sqrt3-1)/2$ by $i+k\le\sqrt{2(i^2+k^2)}$. Equality $d_0=0$ is excluded by parity. We initially track first crossings only, and verify below there is no return or second level.

**Case $d_0<0$.** The extreme pair $z$ crosses first. Ignoring all later hits, the adjacent half phases become
$$
 p_x=t+kF,\quad p_y=t+iF,\quad
 F=\frac{(j-i-k)t+j f_z}{D^2}.
$$
Both increase strictly to their endpoints. At $\pi$,
$$
 F(\pi)=\frac{i+k-j}{D^2}
 \left(\frac{2j^2}{i^2+k^2+j(i+k)}-1\right).
$$
If this is nonpositive, no further hit is needed. Otherwise $j>k>i$ and $x$ reaches 1 first, since at such a crossing before $\pi$ one needs $F>0$. After that the adverse term $-ik f_x/D^2$ in $p_y$ is dominated in derivative by $ij f_z/D^2$, since $\theta-\alpha_z>\theta-\alpha_x$ and both angles lie in $[0,\pi/2]$. Therefore any hit of $y$ is transverse. Even if $y$ hits, the own term of $x$ dominates the adverse term from $y$ in derivative since $i^2+j^2>ik$. All hit phases stay above 1.

**Case $d_0>0$.** Now $j>i+k$ and $x$ hits first. Until $y$ crosses, discard any positive contribution from a hit of $z$ and consider
$$
 P=u_y t-ik f_x/D^2.
$$
At $\pi$ this equals
$$
 1+\frac{i d_0}{D^2}\left(1-\frac{2k^2}{D^2 u_x}\right)>1,
$$
because $j>k$. Its derivative divided by $\sin\theta$ is strictly decreasing on $(\alpha_x,\pi)$, since $\sin(\theta-\alpha_x)/\sin\theta$ is strictly increasing. Thus $P$ first crosses 1 with positive derivative and then remains above 1, even if it turns down. Adding a possible increasing $z$ term can only advance this first crossing into the increasing part and keeps the phase above 1 thereafter. The own term from $y$ is increasing too. The same derivative dominance as before keeps $x$ increasing after a hit of $y$. The extreme phase always increases. Simultaneous transverse hits cause no ambiguity, as (5) starts with zero position and derivative.

**No half phase reaches 2.** Each $f_e$ is bounded by $2(U-1)/U$, using the first crossing angle. For $d_0>0$, the positive row sums of $C$ are at most $3/2$ (the diagonal is at most one and each cross term is at most $1/2$, with the extreme row sum $u_z<1$). Hence $p_e\le U+3(U-1)/U<2$. For $d_0<0$ with just the extreme hit, $p_z\le U+2(U-1)/U<2$, and both other half phases are at most 1. If another hit occurs, then $2j^2>i^2+k^2+j(i+k)$, so $(i+k)/j<\sqrt5-1$. Hence $U<1+(\sqrt5-2)$, the extreme row sum is $U$, and again $p_e\le U+3(U-1)/U<2$. These bounds on the constructed path rule out any omitted earlier crossing. Its strictly transverse interior hits force each subsequential limit to follow it by (1). This proves Theorem 1.

**An ordering check.** For $(3,5,19)$ the first comparison has $w_3/3=w_5/5=-8/3$. In the fast-time equations, the two prospective hitting times after the 19 hit have the same linear term $8\tau/3$ about 1. The quadratic coefficients are $-579368/9025$ for 3 and $-738134/27075$ for 5 (the latter arrival is unchanged to order two by the 3 hit). The former is smaller. The accompanying program checks the ordering by propagating the affine laws for $X$ through second order. The finite comparison in §1 covers arbitrary tie orders.

**Example.** For $(1,3,5)$ the initial displacement in that order is $(-8/3,-2,2/3)$. The selected order is $(5,3,1)$ with $B=(4,-4,-8)$ in that order and $(u_x,u_y,u_z)=(32,20,44)/35$. Only $z$ crosses, at $\cos\alpha_z=-13/22$. Thus $Z(\pi)=(2B+2(9/22)(1,0,-5))/35$ in the selected order, giving the claimed answer after permutation.
## 4. An extra family and a limit of the escape argument

**Theorem 2.** Suppose the entries are $(a,b,c)$ with $a,b$ odd, $c$ even, $g=\gcd(a,b)$, $D^2=a^2+b^2+c^2$. If
$$
 2g b c\le D^2\gcd(a,c),\qquad 2g a c\le D^2\gcd(b,c), \tag{6}
$$
the limit is $2\sigma g (b,-a,0)/D^2$, where $\sigma$ is the eventual sign of $(b,-a,0)\cdot W$ at pair events. The sign selection terminates after finitely many fast periods. For instance $(a,b,c)=(3,9,56)$ has $g=3$, $D^2=3226$, and $\gcd(a,c)=\gcd(b,c)=1$. The left sides of (6) are $3024$ and $1008$, both below $3226$, and $3\nmid56$. This replacement example was suggested in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15422#issuecomment-8231362435).

**Proof.** The only coincident pair has normal $n=(b,-a,0)$. Write $P=n\cdot W$. At the $g$ common events per period its velocity jumps by $(a^2+b^2)$ times the sign of $P$, using either selected sign at zero. All other impulses are fixed and period two with zero net sum. Set $d(u)=P(u+2)-P(u)$. Then $d^2$ is convex on the half-line. Between jumps its second derivative is $2(d')^2$. Each jump of the first derivative is nonnegative because $d$ times the difference of the two selected signs is nonnegative, including at ties.

If $P$ is bounded, $d^2$ is bounded and nonincreasing. All impulse times, values and slopes lie in fixed discrete rational grids (use the common denominator of the positions in fast time and the saw values). Hence $d^2$ is eventually constant at period endpoints and so everywhere on the tail. Then $d$ is constant there by continuity and is zero by boundedness of $P$. But a periodic velocity is impossible. The sum of $g$ signs is odd, hence nonzero. Thus $P$ is unbounded.

For a direct stopping test, bound the variation of $P'$ in a period by $K$ from the finite impulse list. If $P$ at even times were bounded, the even-time slopes would be bounded by the displacement and $K$, contradicting unboundedness. If the slopes were bounded but the even positions unbounded, one could keep a fixed strict sign for arbitrarily many subsequent periods by starting sufficiently far out. The velocity would then gain $g(a^2+b^2)$ in that direction per period. Hence even-time slopes are unbounded. Choose the first even time with absolute slope larger than $5K$ and use its sign. Throughout the preceding period the signed slope is greater than $4K$, and its net change is positive by the choice of the first crossing. Thus some coincident event has that selected sign and signed position at least zero. At the period end both signed position and signed slope are strictly positive, with slope larger than $K$. Thereafter the sign persists and each period increases the signed slope. This is a finite test in the fast system, even if intermediate ties require the rational comparisons of §1.

By the departure test the initial chamber is fixed, with $B=\sigma g n$. The path $B(1-\cos\theta)/D^2$ stays strictly below phase magnitude 2 for the coincident pair, and (6) keeps the other phase magnitudes below 1 in the open angular interval. This proves the formula.

**Why the unrestricted question remains.** For $(12,20,49)$ the first two positions have even gcd and are the only odd-over-odd pair after reduction. The limiting fast orders in one period, by track values, are $20$ first twice then $12$ first twice. The final velocity change is zero and the displacement is $(23520,39200,-80360)/2940$. In particular $(20,-12,0)$ annihilates the displacement. These strict orders repeat by translation in each period. This is an exact finite sum checked in the accompanying program. The fast projection can therefore stay bounded. This is not a disproof of convergence of the original counts. The selection at longer scales in such cases, other multiple-coincidence patterns and later walls outside the proven classes remain open here.
