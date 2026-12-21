# Floquet approximation for dissipative lattices at all times under local damping, and a sharp obstruction to Lindblad accuracy

Denis Titov · Independent researcher · [PC-5157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5157)

## 1. Result

Consider a periodic Markovian drive on finite quantum lattices with bounded local dimensions, finite range and uniformly bounded local strength. The comparison is in operator norm on observables initially on at most $b$ sites, with a bound independent of the ambient volume. Disconnected supports are allowed. We use a graph with uniformly bounded balls of each fixed radius. Except in the polynomial-growth estimate, no large-radius growth condition is needed.

Here is the distinction between the approximations. Write $h=JT$, $\tau=Jt$, where $J$ bounds the interaction in §2. Work in dimensionless time.

* For all drives as above the truncated logarithm $D$ in §2 has exponentially decaying interactions. Its stroboscopic error is exponentially small in $1/h$ for $\tau\le c/h$ with sufficiently small fixed $c$. For polynomial ball growth the longer exponential window of [#268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) also applies, as recalled below.
* With sufficient local damping in the explicit sense of §4 the error of this same signed approximation is $O_b(\|A\| e^{-c'/h})$ **uniformly over every time**. This requires no positivity of the truncated evolution. Under the same damping the period average is a Lindblad approximation with $O_b(\|A\|h)$ error at every stroboscopic time. A sufficient condition yielding all-time $O_b(\|A\|h^2)$ accuracy for a noncommuting Lindblad truncation is given in §5.
* The linear order for Lindblad approximation cannot be improved uniformly over even this damped class. In §6 a driven three-level system forces error at least $c_0 h$ at a bounded physical time for every time-independent Lindblad generator on that system, even if its norm is unbounded as $h\to0$.
* Periodic quasi-local micromotion extends the signed estimates to intermediate times. A CPTP partial step works when the static approximation is Lindblad. Continuous invertible CPTP micromotion with a CPTP inverse is not assumed.

The main new conclusions over [the earlier proof](https://github.com/DTitovAI/physics-commons-research/blob/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/pc-5157/proof.md) are the subset estimate with a damped characteristic, the all-time and general-geometry consequences and the lower bound against every Lindblad logarithm branch. We include the local interpolation argument from that proof for clarity.

## 2. Period interpolation

A term on $X$ acts as the identity superoperator off $X$. Its norm is the completely bounded operator norm of its adjoint, equivalently the diamond norm. This gives submultiplicativity, stability under adding spectator sites and ordinary operator norm control on observables.

Suppose the measurable periodic generator has a decomposition into maps on connected sets of size at most $r$ with

$$
 \sup_{t,x}\sum_{X\ni x}\|\mathcal L_X(t)\|\le J.
$$

It generates CPTP propagators between every pair of ordered times. We take each term Hermiticity preserving and trace annihilating. This entails no local positivity assumption. One can first take the Hermiticity-preserving part and then subtract $\{\mathcal L_X^\dagger(I),\cdot\}/2$ in adjoint picture (at most a factor two in the bound). These changes preserve the sum. Disconnected finite-range terms can be enlarged to bounded connected hulls. This costs only a fixed ball-volume factor. With uniformly bounded site dimensions all usual local superoperator norms are equivalent on these fixed supports.

Measure time in units of $J^{-1}$ and write $h=JT$ for the dimensionless period, $\tau=Jt$ for dimensionless time. The zero generator is trivial. Let $L(s)=\mathcal L(Ts)/J$ at phase $s\in[0,1]$. Define $U_z(s)$ by $\partial_s U_z(s)=zL(s)U_z(s)$, $U_z(0)=I$, and $U_z=U_z(1)$. The formal Taylor logarithm is

$$
 \log U_z=\sum_{p\ge1}z^p\Omega_p,\qquad Q_m(z)=\sum_{p=1}^m z^p\Omega_p.
$$

Set $E=e^{4r}$, $m=\lfloor1/(64Eh)\rfloor$ and $D=Q_m(h)/h$. Only sufficiently small $h>0$ is used. For $J=0$ all comparisons are exact identities. The physical generator is $JD$.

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

### A small local perturbation realizing the truncated period exactly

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

The interpolation is also useful at low truncation orders. For any fixed $k\ge1$ take $Q_k$ and a small **fixed** radius $R_0$ depending on $r,k$ in place of $2h$. The finite sums for $Q_k$ and $Q_k'$ obey $\|Q_k\|_{3,R_0}=O(R_0)$ and $\|Q_k'\|_{3,R_0}=O(1)$. Removing degrees below $k$ in (4) now gives $N_{1/2}(R(s))\le C_{r,k} h^k$. For either truncation the locality result is $N_3(D)\le 2E$ for sufficiently small $h$.

## 3. Signed perturbations via all subsets

Let $L_t$ denote the dimensionless exact generator at time $t$ and $R_t$ any trace-annihilating perturbation term by term with $N_{1/2}(R_t)\le\epsilon$. Write $\mathcal E(t,u),\mathcal V(t,u)$ for the exact and perturbed forward propagators. Suppose
$$
 L_t=\sum_i\gamma_i(t)(E_i^*-\mathrm{id})+G_t,\qquad
 \gamma_i(t)\ge\gamma(t)\ge0,\qquad
 \sup_i\sum_{X\ni i}\|G_{t,X}\|_{\diamond}\le j(t).
$$
Here $E_i$ is the Heisenberg reset to the expectation in a fixed one-site state times identity at $i$. The dual acts on states. Different $E_i$ commute and have norm one. $G_t$ generates CPTP dynamics with trace-annihilating local terms on at most $r$ sites. One can always use $\gamma=0$, $G_t=L_t$, $j=1$. In the split case $J$ can be chosen to bound the strength of the supplied split.

Define $q_i=I-E_i$ as maps and $q_S=\prod_{i\in S}q_i$, with $q_\varnothing=I$. For $z\in[0,1/8]$ put
$$
 c(t)=4r(5/4)^{r-1}j(t)-\gamma(t),\qquad y'=c(t)y+\epsilon,\qquad y(0)=0 .\tag{6}
$$
For every $\tau$ with $0\le y(t)\le1/8$ on $[0,\tau]$ we claim
$$
 \|(\mathcal V(\tau,0)^*-\mathcal E(\tau,0)^*)A\|
 \le\big[(1+2y(\tau))^b-1\big]\|A\| . \tag{7}
$$

To prove it evolve backwards through the specified interval, setting $B(s)=\mathcal V(\tau,\tau-s)^*A$, $B_0(s)=\mathcal E(\tau,\tau-s)^*A$, and
$$
 F(s,z)=\|B(s)-B_0(s)\|+\sum_{S\ne\varnothing} z^{|S|}\|q_S B(s)\|.
$$
The empty coefficient is the **difference**. All sums are finite in each system. At almost every time the derivative of $B$ is $(L_t+R_t)^*B$ for $t=\tau-s$. A CPTP adjoint evolution cannot increase the operator norm, so a forcing term adds at most its norm to the upper derivative. This follows by variation of constants, also for time-dependent generators. For nonempty $S$ the on-site resets at sites of $S$ give exactly $-\sum_{i\in S}\gamma_i(t)q_SB$. Retain the other resets and the whole of $G_t^*$ as a contractive generator. The resulting damping contribution is at most $-\gamma(t)z F_z$.

For $M_X$ supported on $X$ with $M_X(I)=0$,
$$
 \|M_X B'\|\le \|M_X\|_{\rm cb}\sum_{i\in X}\|q_i B'\|
$$
by subtracting $\prod_{i\in X} E_i B'$ and telescoping. Let $D=S\cap X$ and $U=S\setminus X$. The commutator $[q_S,G_{t,X}^*]$ is zero for $D=\varnothing$, and otherwise its action on $B$ is bounded by
$$
 2^{|D|+1}\|G_{t,X}\|_\diamond\sum_{i\in X}\|q_{U\cup\{i\}}B\| .
$$
Use the preceding inequality on $q_U B$ for the first term and factor out $q_i$ for any $i\in D$ for the second. Sum over $D\ne\varnothing$, then $X$ and $U$. Since
$\sum_i\sum_{U\not\ni i} z^{|U|}\|q_{U\cup\{i\}}B\|=F_z$,
the result is at most $2j(t)((1+2z)^r-1)F_z$.

For $R_t$ no commuting past the active sites is necessary. The same estimate for $q_S R_{t,X}^*B$ uses $2^{|D|}$ and includes $D=\varnothing$. At $S=\varnothing$ use the difference equation with forcing $R_t^*B$. The sum costs at most $\epsilon F_z$ since $(1+2z)^{|X|}\le e^{|X|/2}$. Therefore
$$
 F_s\le(c(\tau-s)z+\epsilon)F_z .
$$
Evaluating along $z=y(\tau-s)$ makes the derivative nonpositive. This is an inequality for absolutely continuous finite sums and holds through zeros of individual norms by integration. At $s=0$ only subsets of the original support contribute. Using $\|q_i\|\le2$ gives (7). No constant is raised to the number of lattice sites.

## 4. Windows and intermediate times

Take $\epsilon=C_r2^{-m}$ from §2, or $\epsilon=C_{r,k}h^k$ at fixed order. Without any damping, $c=C_r'>0$ gives $y(t)=\epsilon(e^{C_r't}-1)/C_r'$. For example with $\alpha=(\log 2)/(64E)$ the optimal truncation has exponentially small error up to dimensionless time $\alpha/(2C_r'h)$ on all bounded-degree graphs. At fixed order one can take $k\log(1/h)/(2C_r')$. On polynomial-growth lattices the separate connected-tree estimate in [#268, §§4–5](https://github.com/DTitovAI/physics-commons-research/blob/3f94fc53a91c2dcb72252521aef2c01f1e0cc7d2/pc-5157/proof.md) gives $C_b\|A\|q/(1-q)$ for $q=C\epsilon\tau(1+\tau)^d<1$ when balls grow at most as $(1+l)^d$. No result here depends on that longer-window estimate.

For an all-time result suppose $\int_u^t c(v)\,dv\le K-\mu(t-u)$ for every $t\ge u$, with $K$ bounded and $\mu>0$ independent of volume and period. This holds if the periodic $c$ has average at most $-\mu$ and uniformly bounded magnitude, by splitting into full cycles and a remainder. Then $y(t)\le e^K\epsilon/\mu$ for every $t$. This proves a uniform error at most
$$
 \|A\|[(1+2e^K\epsilon/\mu)^b-1]
$$
as soon as $e^K\epsilon/\mu\le1/8$. Even infinitely many insertions of a nonpositive approximation require no contractivity assumption on it.

For $\tau=(n+s)h$, $0\le s<1$, put $P(s)=V(s)e^{-sQ(h)}$ with the interpolation in §2. Both endpoints give identity, so this is continuous and periodic. The perturbed dynamics is $P(s)e^{\tau D}$. For fixed local input in the adjoint picture, $P(s)^*A-A$ has a decomposition into enlargements $Y$ of the initial support with $\sum_Y e^{|Y|/4}\|\text{summand}_Y\|\le C_b h\|A\|$. Indeed expand the two short segments by Dyson, allowing negative time for the second. The absolute total duration is at most $2h$. Both generators have bounded $N_{1/2}$. An added term must touch the current set $Y$ since it kills identity. Reducing a weight exponent by $\delta$ at one step pays for the factor $|Y|$ by $|Y|e^{-\delta|Y|}\le1/(e\delta)$. In order $j$ spend $1/4$ equally, and the simplex factor $1/j!$ makes the tail geometric for small $h$. Each added support is connected to one of the initial sites, so there is also exponential decay in distance. This establishes the claimed quasi-locality. When $D$ generates CPTP maps, another CPTP approximation is $U_h(s)e^{nQ(h)}$. In (7) turn off $R_t$ in the last fraction, keeping the same upper bound. This uses a physical partial cycle without requiring a CPTP inverse.
## 5. Positive regimes beyond a commuting truncation

The period average always generates CPTP maps by convexity. If all noise is constant and commutes with all driven Hamiltonian commutators, all higher Magnus terms are Hamiltonian, so even the optimal truncation is Lindblad.

Here is a different sufficient test for **second order**. Take a fixed sum $L_0=\sum_X L_{0,X}$ of bounded, finite-range Lindblad generators, and let the time dependence consist of bounded one-site Hamiltonians $H_i(s)$, not required to commute with the noise. Allow a fixed one-site reset component separately. Require each block with a nontrivial dissipative correction to have a noise matrix bounded below by $\delta I$ for some uniform $\delta>0$ in a Hilbert–Schmidt orthonormal traceless basis of the block. For one-site terms one can group the reset and a small full depolarizer, or use a maximally mixed reset. Hamiltonian blocks alone need no such condition.

Indeed $D_2=\Omega_1+h\Omega_2$ has
$$
 \Omega_2=\tfrac12\int_{s>u}[L(s),L(u)]\,ds\,du.
$$
All constant-constant brackets cancel. The terms involving a dissipative block are brackets with one-site Hamiltonians in that same block. They preserve Hermiticity, annihilate trace and have bounded norm per block. In the decomposition of a Hermiticity-preserving trace-annihilating map into commutator and dissipative parts the latter coefficient matrix is the compression of its unnormalized Choi matrix to the vectorized traceless subspace, up to the basis convention. To see this, expand in $\rho\mapsto F_i\rho F_j^\dagger$ including the normalized identity, subtract the dissipator with the traceless-traceless coefficients and use trace annihilation to turn the remaining $B\rho+\rho B^\dagger$ into a commutator. Thus the matrix correction on each fixed-size block is bounded by a fixed multiple of $h$ in norm. If it is below $\delta$, every corrected block is Lindblad. Full depolarizing noise with a smaller anisotropic jump on each edge, dominant one-site maximally mixed resets, and rotating on-site fields give examples with nonzero brackets. The all-time second-order statement follows from §§2–4. Strict positivity on a block would not by itself control higher commutators on enlarged supports.

## 6. A branch-independent obstruction, with strong resets

Use physical time and write $\mathscr D_V(\rho)=V\rho V^\dagger-\{V^\dagger V,\rho\}/2$, $E_{ij}=|i\rangle\langle j|$, $P_i=E_{ii}$, $X_{ij}=E_{ij}+E_{ji}$. On a qutrit put
$$
 B(\rho)=100(P_0\operatorname{tr}\rho-\rho)+\mathscr D_{X_{01}}(\rho)+\mathscr D_{X_{12}}(\rho).
$$
In the first and second halves of each period use respectively
$$
 L_1=B+2\mathscr D_{P_0+E_{21}},\qquad
 L_2=B+2\mathscr D_{P_0+E_{12}}.
$$
These are GKLS generators. The remaining strength after subtracting the reset is at most $2+2+4=8$ in physical units. Thus (6) is strictly damped for $r=1$. One may take any fixed $J\ge208$. This system can also occur as an independent site of a product drive.

Let $F_T=e^{TL_2/2}e^{TL_1/2}$ and $M=(L_1+L_2)/2$. At this fixed dimension the logarithm near identity satisfies
$$
 D_T=T^{-1}\log F_T=M+(T/8)[L_2,L_1]+O(T^2).
$$
Diagonals form an invariant subspace. There is no instantaneous $0\to2$ jump in either half. Both $0\to1$ rates are one, while $1\to2$ has rate three in the first half and one in the second. Hence
$$
 \operatorname{tr}(P_2D_T(P_0))=-T/4+O(T^2). \tag{8}
$$
For any positive semigroup generator $G$, $\operatorname{tr}(P_2G(P_0))\ge0$ by differentiating a nonnegative function at zero. The obstruction so far is only to the principal branch.

**Ruling out other branches.** On the real vector space of Hermitian matrices $M$ has simple real spectrum. On the traceless subspace subtracting the reset shifts all eigenvalues by $-100$. Before that shift, the population block is the symmetric path with rates $1,2$, giving $-3\pm\sqrt3$ apart from zero. In the real and imaginary $01,02$ coherence sectors the blocks are
$$
 \begin{pmatrix}-3\pm1&1\\1&-5/2\end{pmatrix}.
$$
The $12$ coordinates have eigenvalues $-5/2\pm1$. These entries follow by applying the jumps to each matrix unit. The two mixing blocks have eigenvalues $(-9\pm\sqrt{17})/4$ and $-2,-9/2$ respectively. All eight are distinct and strictly negative. Trace preservation gives the remaining simple zero after including the reset.

Fix $t_0=1/100$ and $n=\lfloor t_0/T\rfloor$. Both $F_T^n$ and $e^{t_0 M}$ act on that same real space, with the first converging to the second. The latter has simple positive eigenvalues. In a fixed sufficiently small ball around it all real matrices still have simple positive eigenvalues, by separation and conjugation. A real logarithm there is unique: it commutes with its exponential, so each one-dimensional real eigenspace is invariant, fixing its real eigenvalue. The principal logarithm is Lipschitz on a smaller ball by analyticity. In particular $\log F_T^n=nT D_T$ by uniqueness.

If $e^{nT G}$ lies in the smaller ball for a GKLS generator $G$ on the qutrit, its logarithm is $nTG$ regardless of the size of $G$. In any fixed induced norm the log comparison and (8) imply
$$
 \|e^{nT G}-F_T^n\|_{1\to1}
 \ge c\, nT\,\|G-D_T\|_{1\to1}\ge c' T
$$
for small $T$. Here the norm is induced by trace norm on Hermitian matrices. Outside the ball a fixed positive lower bound holds by taking $T$ smaller. By duality this proves an operator-norm error of at least $c'T$ for some unit observable. Equivalently one can take the maximum over a fixed Hermitian basis at a cost depending only on dimension. The obstruction is to uniform accuracy on all local observables, with the same system space and no ancilla or adjustable stroboscopic kick. It does not preclude specially selected observables having smaller errors.

The average generator attains order $T$ uniformly in time for this drive by §4. Hence this order is sharp in the worst case for time-independent Lindblad approximation on the damped class. This last conclusion goes beyond failure of the formal generator to be Lindblad.

## 7. Context

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5157) asks for a sufficient uniform time window, the structural role of complete positivity and the intermediate-time extension. For the Hamiltonian background see [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797). Non-embeddability and high-frequency positivity problems are known, including [Schnell, Eckardt and Denisov](https://arxiv.org/abs/1809.11121), [Schnell, Denisov and Eckardt](https://arxiv.org/abs/2107.10054) and [Mizuta, Takasan and Kawakami](https://arxiv.org/abs/2008.13104). For stability of open systems compare [Cubitt et al.](https://arxiv.org/abs/1303.4744) and [Lucia et al.](https://arxiv.org/abs/1409.7809). The local sign-indefinite perturbations here are controlled by an explicit subset inequality. Mere rapid mixing is not being substituted for the damping assumption. The argument does not identify the maximal possible time window of each individual drive.
