# A volume-independent exponential time window for Floquet–Magnus dynamics of a Markovian lattice

Denis Titov, independent researcher. AI-assisted mathematical submission for [Physics Commons PC-5157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5157). See [scope, references and checks](README.md).

## 1. Statement

Use Schrödinger order for superoperator products, with the latest time on the left. Work on any finite lattice graph with

$$
 |B(x,l)|\le B(1+l)^d.
$$

Constants are uniform in the graph. Fixed-dimensional boxes and tori have this property. A term on $X$ acts as the identity superoperator off $X$. Its norm is the completely bounded operator norm of its adjoint, equivalently the diamond norm. This gives submultiplicativity, stability under adding spectator sites and ordinary operator norm control on observables.

Suppose the measurable periodic generator has a decomposition into maps on connected sets of size at most $r$ with

$$
 \sup_{t,x}\sum_{X\ni x}\|\mathcal L_X(t)\|\le J.
$$

It generates CPTP propagators between every pair of ordered times. We take each term Hermiticity preserving and trace annihilating. This entails no local positivity assumption. One can first take the Hermiticity-preserving part and then subtract $\{\mathcal L_X^\dagger(I),\cdot\}/2$ in adjoint picture (at most a factor two in the bound). These changes preserve the sum. Disconnected finite-range terms can be enlarged to bounded connected hulls. This costs only a fixed ball-volume factor. With uniformly bounded site dimensions all usual local superoperator norms are equivalent on these fixed supports.

Measure time in units of $J^{-1}$ and write $h=JT$ for the dimensionless period, $\tau=Jt$ for dimensionless time. The zero generator is trivial. Let $L(s)=\mathcal L(Ts)/J$ at phase $s\in[0,1]$. Define $U_z(s)$ by $\partial_s U_z(s)=zL(s)U_z(s)$, $U_z(0)=I$, and $U_z=U_z(1)$. The formal Taylor logarithm is

$$
 \log U_z=\sum_{p\ge1}z^p\Omega_p,\qquad Q_m(z)=\sum_{p=1}^m z^p\Omega_p.
$$

**Theorem.** Put $E=e^{4r}$, $m=\lfloor 1/(64Eh)\rfloor$ and $D=Q_m(h)/h$. For sufficiently small $h$ depending only on the local constants, the physical effective generator $JD$ is time independent, Hermiticity preserving and trace annihilating. It has a decomposition on connected sets with
$\sup_x\sum_{X\ni x}e^{3|X|}\|D_X\|\le 2E$.
There is a continuous period-one family $P(s)$ of quasi-local linear maps with $P(0)=P(1)=I$. If $\tau=(n+s)h$, $n\ge0$, $0\le s<1$, then for any observable supported in a fixed connected hull $I_0$,

$$
 \left\|\mathcal U(t,0)^\dagger A-
    \left(P(s)e^{\tau D}\right)^\dagger A\right\|
 \le C_{I_0}\|A\|\frac{q}{1-q},\qquad
 q=C\,2^{-m}\tau(1+\tau)^d<1. \tag{1}
$$

The constants are independent of lattice size, waveform, period and number of periods. In particular the right side tends to zero exponentially in $1/h$ uniformly up to $\tau=\exp(c/h)$ for any fixed $0<c<(\log 2)/(64E(d+1))$. Taking $s=0$ gives exactly the requested stroboscopic comparison. The estimate concerns local observables. It does not imply small global diamond distance, positivity of the truncated generator, or a heating-time lower bound for an open system. Section 6 gives CPTP alternatives.

There are two steps. We realize a period of the effective map by perturbing the *exact* drive by exponentially small local terms. We then estimate every order of response to those terms using only contractivity of the unperturbed propagator.

## 2. Interaction estimates and truncation

Write $N_a(H)=\sup_x\sum_{X\ni x} e^{a|X|}\|H_X\|$ for a specified interaction representation. All commutators below are represented by unions of overlapping supports. For $b>a$,

$$
 N_a([H,K])\le \frac{4}{e(b-a)}N_b(H)N_b(K). \tag{2}
$$

Indeed, put the marked site in either set, sum the other set over their possible intersection sites, use the factor two in the commutator bound and absorb $|X|$ with $|X|e^{-(b-a)|X|}\le1/[e(b-a)]$. Connectedness is preserved. Dividing a loss $\Delta$ equally over $j$ nested brackets gives the factor $(4j/(e\Delta))^j\le (4/\Delta)^j j!$. This estimate works for either nesting order. For series we use the sum of the coefficient norms times $R^p$ at radius $R$. Products of scalar majorants control the corresponding bracket series.

Here is a formal justification of the Lie representation and its size. For a step drive, the time-ordered series is a product of exponentials of formal letters. With coproduct $\Delta_0 x=x\otimes1+1\otimes x$ on letters and multiplicative extension, the product is group-like. Its logarithm is primitive, since its two tensor copies commute. A homogeneous primitive polynomial of degree $p$ equals the sum of its words with each word replaced by its left-nested commutator divided by $p$. To verify this, apply multiplication after $(S\otimes Y)\Delta_0$, where $S$ reverses a word with sign $(-1)^{\text{length}}$ and $Y$ multiplies it by its degree. On a primitive element this gives $p$ times the element. On a letter it gives that letter. On appending a letter $x$ to a nonempty word $w$ it gives the commutator of the previous output with $x$, by expansion and $\sum S(w_{(1)})w_{(2)}=0$. The last cancellation follows by induction on word length. This proves the replacement rule. Equivalently each letter is integrated over its ordered time variables. Bounded measurable finite-volume drives follow by approximation by interval averages in $L^1$, which preserve the local bound. All finite-order integral identities pass to the limit.

In degree $p$ the logarithm has one product of ordered integrals for each composition of $p$, with coefficient of magnitude at most one. The total simplex volume in each product is at most one. There are $2^{p-1}$ compositions. Since $N_4(L)\le E$, applying (2) to the $p-1$ brackets with total loss one gives

$$
 N_3(\Omega_p)\le E(8E)^{p-1}(p-1)!. \tag{3}
$$

This bound also controls the sum of the norms of the displayed interaction contributions at each marked site. At $R=2h$, successive scalar bounds for $Q_m$ have ratio at most $16Ehm\le1/4$. Consequently

$$
 \|Q_m\|_{3,R}\le (4/3)RE\le1/24,\qquad
 \|Q'_m\|_{3,R}\le(16/9)E.
$$

Here $\|\cdot\|_{a,R}$ denotes the absolute series majorant just defined. These inequalities imply the claimed locality of $D$. Each nested term remains trace annihilating and Hermiticity preserving over real time. We have used a *formal* logarithm to finite order only.

## 3. A small local perturbation realizing the truncated period exactly

For invertible maps use $\operatorname{Ad}_W K=WKW^{-1}$. Put $Q=Q_m$ and

$$
 F(z)=U_z^{-1}e^{Q(z)},\qquad
 F'(z)F(z)^{-1}=\operatorname{Ad}_{U_z^{-1}} H(z),
$$
$$
 H(z)=\sum_{j\ge0}\frac{\operatorname{ad}_{Q(z)}^j Q'(z)}{(j+1)!}
             -U'_z U_z^{-1}. \tag{4}
$$

The first sum is the right logarithmic derivative of the exponential, obtained by integrating the conjugated derivative from zero to one. The second term is
$\int_0^1\operatorname{Ad}_{U_z(1,u)} L(u)\,du$,
with $U_z(1,u)=U_z(1)U_z(u)^{-1}$. Its nested commutator integrals of order $j$ have volume at most $1/j!$. Inverse conjugation has the reversed ordering and the same absolute bounds. These formulas are exact in finite volume.

The $N_2$ series majorant of the first sum at $R$ is at most $\|Q'\|_{3,R}/(1-4\|Q\|_{3,R})$. For the second it is at most $E/(1-4RE)$. Both bounds follow from (2). The operator coefficients of $H$ in degrees $0,\ldots,m-1$ vanish since $e^{Q(z)}$ and $U_z$ agree through degree $m$. Discard those degrees as whole zero maps before taking local norms. This avoids any claim that two chosen support decompositions coincide term by term. Thus for $|z|\le h$ the remaining interaction has $N_2(H(z))\le C_r2^{-m}$.

Now take

$$
 V(s)=U_h(s)F(sh),\qquad
 R(s)=\operatorname{Ad}_{U_h(s)}\operatorname{Ad}_{U_{sh}^{-1}} H(sh).
$$

The endpoints are $V(0)=I$ and $V(1)=e^{Q(h)}$. Direct differentiation gives $\partial_s V=h(L(s)+R(s))V$. For the two remaining conjugations spend interaction widths $2\to1\to1/2$. The geometric majorants are bounded by $(1-4hE)^{-1}$ and $(1-8hE)^{-1}$, respectively. Therefore

$$
 \sup_s N_{1/2}(R(s))\le C_r2^{-m}. \tag{5}
$$

The real-time terms of $R$ are Hermiticity preserving and trace annihilating by their commutator representations. The construction needs no global norm bound on the inverse channel. Extend the perturbed generator periodically. Its propagator at dimensionless time $(n+s)h$ is $V(s)e^{nQ(h)}$.

## 4. Stability for signed local perturbations

We prove the estimate used with (5). In dimensionless time let the exact propagators be CPTP with local bound one and connected supports of at most $r$ sites. Let $R$ be an arbitrary time-dependent sum of local trace-annihilating maps on connected sets with $N_a(R)\le\epsilon$ at each time, for some fixed $a>0$. Positivity of the perturbed evolution is unnecessary. For an observable with connected hull of size $b$, we claim that the norm of the $k$th Duhamel term of the difference, for $k\ge1$, is bounded by

$$
 C_b\|A\|\,[C_{a,r,B,d}\epsilon\,\tau(1+\tau)^d]^k. \tag{6}
$$

**Fixed insertions.** Fix the ordered times and supports $Z_1,\ldots,Z_k$, put $S=\sum_i|Z_i|$ and divide out the individual norms of the insertions. Omit zero factors. In the adjoint expression the earliest insertion is leftmost after the initial exact propagator. Each normalized insertion kills the identity. The trivial bound is $\|A\|$ by exact contractivity. Mark one anchor in each $Z_i$ and one in the observable hull. Let $\ell$ be the minimum spanning tree length on these $k+1$ labelled points in the graph metric, allowing repeated positions.

We give the second estimate explicitly because a direct telescope with the truncated semigroup would assume precisely the contractivity that may fail. Write $W(u,v)=\mathcal U(v,u)^\dagger$ in dimensionless variables. Carry a product $K$ of active maps on disjoint supports toward $A$ from left to right. Past factors on the left can be bounded by their norms. On a free interval use

$$
 K W(u,v)= W(u,v)K+
 \int_u^v W(u,w)[K,L(w)^\dagger]W(w,v)\,dw. \tag{7}
$$

This follows by differentiating $W(u,w)K W(w,v)$. On meeting a prescribed insertion, commute it past the disjoint active factors, leave the factors it touches on the left as bounded past factors and make the insertion active together with the untouched ones. It may join several active supports, or start a new component.

In the integral only generator terms on $X$ hitting the active union enter. In the positive branch $K L_X^\dagger$, move the touching factors to the bounded left part and activate $L_X^\dagger$ together with the untouched factors. In the negative branch $-L_X^\dagger K$ put $L_X^\dagger$ on the bounded left part and retain all active factors. In either case extract its norm once. The new active list is still disjoint and each member kills the identity. Iterate (7) on the remaining interval. There are at most $k$ active maps and their total support size is bounded by $S+rk\le(1+r)S$, since each free step replaces at least one map or leaves the list unchanged. The sum of next-step weights, including both branches, is at most $2(1+r)S$.

Record a link whenever touching active sets are replaced by a new set. Since $R$ was assumed to have connected supports, each prescribed support remains connected through recorded sets to a currently active one. At the end every active set must hit the observable hull, since disjoint active maps commute and annihilate an identity factor. Thus every nonzero terminal history with $j$ free steps connects all anchors through sets of total size at most $b+S+rj$. Traversing a spanning tree of that union twice and shortcutting in the graph metric gives $\ell\le2(b+S+rj)$. This holds also when an inserted map acts on several separated sites inside its declared connected hull.

The ordered free times, summed over their distributions among the fixed intervals, have volume at most $\tau^j/j!$. The remainder after $j$ free expansions is bounded by $\|A\|[2(1+r)S\tau]^j/j!$ by the same active-list bound and contractivity, so tends to zero. Thus the expansion is absolutely majorized, and the terminal connectivity condition gives, for any fixed $\lambda>0$, the normalized bound

$$
 \|A\|\min\left\{1,
 e^{-\lambda\ell+2\lambda(b+S)}
 \sum_{j\ge0}\frac{[2(1+r)S\tau e^{2\lambda r}]^j}{j!}\right\}.
$$

Set $\lambda=1/(2r)$. The second entry is at most $\exp(C_r b+C_r(1+\tau)S-\lambda\ell)$. Use $\min(1,e^x)\le e^{\theta x}$ with $\theta=\delta/(1+\tau)$ and $0<\delta\le1$ chosen so $C_r\delta\le a$. The result is

$$
 C_b\|A\| e^{a S}\exp[-\lambda\delta\ell/(1+\tau)]. \tag{8}
$$

**Summing insertions.** For each anchor and time, the sum of the extracted norms weighted by $e^{a|Z_i|}$ is at most $\epsilon$. Bound the remaining exponential in (8) by the sum over all labelled trees of products of the corresponding edge exponentials. For a fixed tree, sum positions from leaves to root. Every edge costs at most $C(1+\tau)^d$, by summation by parts using the ball bound. There are $(k+1)^{k-1}$ labelled trees. The prescribed insertion times have simplex volume $\tau^k/k!$. Since $(k+1)^{k-1}/k!\le e^{k+1}$, this proves (6) after increasing the constants. In finite volume the ordinary Duhamel expansion always converges. The geometric sum of (6) supplies a bound uniform in volume whenever its ratio is less than one. This proves (1) at period boundaries. If $J=0$ the identities are exact.

**Two variants.** If the observable has $b$ sites that may be arbitrarily far apart, take them all as a single contracted root at zero internal cost. The terminal histories then connect every insertion to that root. A tree in the contracted graph has at most $b+S+rj$ edges before shortcutting. Use its shortest-path metric for the spanning length. Each ball in the contracted graph lifts into at most $b+1$ original balls of that radius, which fixes the leaf sum with constants allowed to depend on $b$. In Section 5 the enlargements are then connected to this contracted root. This removes any fixed-diameter requirement for a bounded number of sites.

## 5. Intermediate times

Define $P(s)=V(s)e^{-sQ(h)}$ on the closed unit interval and extend periodically. The two endpoint values are the identity. By construction $P(s)e^{(n+s)Q(h)}=V(s)e^{nQ(h)}$, so the same perturbation estimate on the actual interval proves (1).

For clarity, quasi-locality here means that for each fixed local $A$, $P(s)^\dagger A-A$ is a sum of operators on connected enlargements $Y$ of its hull with $\sum_Y e^{|Y|/4}\|\cdot\|_Y\le C_{I_0}h\|A\|$, where the norm denotes the size of the corresponding summand. Indeed concatenate the two short evolutions for $V(s)$ and $e^{-sQ(h)}$ in their product order. Their total absolute duration is at most $2h$ and both generators have bounded $N_{1/2}$. In the adjoint Dyson series only terms intersecting the current support contribute. Passing from weight $a'$ to $a<a'\le1/2$ costs at most $N_{1/2}/[e(a'-a)]$ per step, since a current support $Y$ contributes at most $|Y|$ possible marked sites. Spend $1/4$ equally over $j$ steps. The time simplex cancels the resulting factorial as in (2), giving a convergent geometric series with its first nonconstant term of order $h$. This also proves an exponentially small distance tail. There is no assumption of CPTP micromotion.

## 6. Complete positivity and scope

* If $L(s)=D_0+\mathcal H(s)$ with $D_0$ a fixed Lindblad generator commuting with every Hamiltonian superoperator $\mathcal H(s)=-i[H(s),\cdot]$, every term after first order consists of Hamiltonian brackets. Thus $D$ is a Lindblad generator. This includes closed systems and commuting noise. The same conclusion holds for any truncation whose conditional Choi matrix is positive. For a CPTP approximation at intermediate times in this case one can instead apply $U_h(s)$ after $e^{nQ(h)}$. Contractivity of that fraction alone does not bound its input's spatial support, but the short-time support estimate in Section 5 applied to $U_h(s)^\dagger A$ and (8) with sufficiently small $\delta$ make the bound summable. Equivalently use the exact generator with $R$ switched off in the last fraction in (6).
* For every drive here, $D_{\rm av}=\int_0^1L(s)\,ds$ generates a CPTP semigroup by convexity. With $m=1$ in the construction, the defect is $O_r(h)$ by the same tail estimate on a *fixed* sufficiently small radius. Thus a universally CPTP approximation at period boundaries, followed by the actual partial cycle if needed, has error $O_{I_0}(h\,\tau(1+\tau)^d)$ on windows where this combination is small. In particular $\tau=o(h^{-1/(d+1)})$ is sufficient. No exponential window is asserted for this fallback.
* The exponential result assumes polynomial ball growth, uniformly bounded interaction range, and fixed local support. It needs no high-frequency convergence of the full Magnus series, mixing, spectral gap, uniform inverse-channel estimate, spatial translation symmetry or nonresonance. The window is a sufficient bound with deliberately conservative constants. Optimality is open.
