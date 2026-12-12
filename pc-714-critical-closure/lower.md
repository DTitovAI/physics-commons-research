# Which missing information can actually change the answer?

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

## 1. Lower bounds

Use the [experiment and notation of the upper estimates](upper.md), in particular $K=t^{-1/(1-h)}$ and $\nu tK^2\le1$. The following are two-sided estimates up to positive constants independent of viscosity and small time in that range. Each fixed finite observation order is considered separately. Let $R_m$ denote risk for instantaneous input $J$. For each of the other two targets $I$ and $E$ the risk is comparable to $t R_m$.

| Initial moments | $0<h<1/3$ | $h=1/3$ | $1/3<h<1/2$ |
|---|---|---|---|
| Through 2 | $1$ | $1$ | $1$ |
| Through 3 | $t^{2h/(1-h)}$ | $t(1+\log(1/t))$ | $t$ |
| Through any fixed $m\ge4$ | $t^{2h/(1-h)}$ | $t$ | $t^{2h/(1-h)}$ |

The upper bounds hold for all the indicated trajectories. The lower bounds already hold for homogeneous laws of smooth data with explicit smooth evolutions. The chosen data may depend on the prediction time and the moment budget. No single pair is claimed to defeat all orders. Every indistinguishable pair gives a lower bound of half its separation for arbitrary prediction rules. In particular the results apply to nonlinear rules.

Coordinates on the box are $x,y,z$. The examples have two horizontal velocity components $b$ depending only on $x,y$ and one vertical component $w(x,y)$. The exact equations are two-dimensional Navier–Stokes for $b$ and passive advection-diffusion for $w$. They give global smooth solutions on the torus. Apply a uniform common translation to the initial field and the solution. It preserves the shell observables and creates a homogeneous law. Equality of initial moment functions before translating suffices. All fixed positive amplitudes $A,B,C$ below are chosen sufficiently small depending only on $h$. They do not decrease with the number of scales. Norms use the normalization of the upper estimates.

## 2. Missing the third moment

Use $b=(0,B r\sin(8x))$ and $w=A\sigma\cos y+C s\sin y\sin(8x)$. Let $r,\sigma$ be independent fair signs and $s=\pm\sigma r$ for the two respective laws. All joint moments through order two and also the full fourth moments agree. Indeed every even moment agrees since the product of the three signs must involve an odd number of factors to have all three exponents odd. The initial shell input is $-ABC\,\sigma r s/4$ by integration against the gradient of the low mode. This gives an order-one gap with fixed sign uniformly through all sufficiently small times and all viscosities in range. One can use (7) of the upper proof with the common bound $tL_h(K)=o(1)$. The initial shell energies coincide, so both integrals of the input difference, with weights one and $\exp(-2\nu(t-s))$, have gaps bounded below by a positive constant times $t$.

## 3. Many active scales when the fourth moment is missing

Take $n$ in a consecutive dyadic set $\mathcal D$ from $n_0\ge8$ to $n_1\le N/4$ with $N$ as in the upper proof. Write
$$
 b=B r\sum_{n\in\mathcal D}n^{-h}(\sin ny,\sin nx),\quad
 w=A\sigma\cos y+C s\sin y\sum_{n\in\mathcal D}n^{-h}\sin ny\cos nx.
$$
All velocities have the prescribed $C^h$ bound for a common choice of amplitudes. A difference at separation $\rho$ costs at most a fixed multiple of $\sum n^{-h}\min(1,n\rho)\lesssim_h\rho^h$ for each sum, by splitting at $1/\rho$. The extra factor $\sin y$ is harmless.

The signs $\sigma,s,\eta$ are independent and fair. Take $r=\eta{\bf1}_{\sigma s=1}$ versus $r=\eta{\bf1}_{\sigma s=-1}$. Simultaneous reversal makes all odd moments zero. Second moments agree since $\mathbb E\sigma s=0$, $\mathbb E r^2=1/2$ and mixed terms containing a single $r$ vanish. The difference of $\mathbb E\sigma s r^2$ is one. Among quartic products of the three amplitudes this is the only differing moment. In componentwise supremum norm on all spatial arguments,
$$
 \|M_4^+-M_4^-\|_\infty\le C_h n_0^{-3h}.
 \tag{8}
$$
Every differing term has three high factors and one low factor.

All initial frequencies pass $S_N$ unchanged. The horizontal field has no low mode and its Euler derivative has none because horizontal frequencies are multiples of $n_0$. The only low vertical mode is $A\sigma\cos y$. Its two real coefficients have zero initial derivative since $\sin mx$ integrates to zero against both $1$ and $\cos nx$. The vertical component cannot produce first modes in $x$ or $z$ in this construction. Hence $J(a)=0$ and $A_N$ from (7) of the upper proof equals the Euler second derivative of shell energy.

For an Euler derivative use $D=\partial_s+b\cdot\nabla$ on functions of $x,y$, so $D w=0$. Differentiating the low cosine coefficient twice gives
$$
 A_N=A\sigma\left\langle w,-\cos y\, b_2^2-\sin y\,D b_2\right\rangle_{s=0}.
$$
The factor is $A\sigma$ because the energy of the low cosine of amplitude $a_0$ is $a_0^2/4$. The term with $b_2^2$ and the high vertical component integrates to zero by the $y$ dependence. For $D b_2$ use the gradient part of $b\cdot\nabla b$. The only frequencies pairing with $\sin^2 y\sin ny\cos nx$ come from the equal-scale interaction at $n$. In fact, transport products are supported at $(\pm m,\pm l)$ with $m,l\in\mathcal D$ and the pressure projection preserves these frequencies. Multiplication by $\sin^2 y$ adds only shifts by zero or $\pm2$, and the shifted frequencies are excluded. The equal-scale convective term is itself a gradient, that of $-\cos nx\cos ny$ times $B^2r^2 n^{-2h}$. Thus its second component is $B^2r^2 n^{1-2h}\sin ny\cos nx$. The spatial average of $\sin^2 y\sin^2 ny\cos^2 nx$ is $1/8$. All terms containing only the low vertical velocity are common in expectation. We obtain exactly
$$
 \mathbb E_+ A_N-\mathbb E_- A_N=-\frac{A B^2 C}{8}\sum_{n\in\mathcal D} n^{1-3h}.
 \tag{9}
$$
Consequently the instantaneous gap at time $t$ has this leading coefficient times $t$ and error $O(K^{-2h})$. The cumulative gap has coefficient $t^2/2$ and error $O(tK^{-2h})$. For energy the factor $t^2/2$ is replaced by $\int_0^t s e^{-2\nu(t-s)}ds\asymp t^2$. Taking $n_0=8$ and the largest dyadic $n_1\le N/4$ proves the order-three lower bounds for $h\ge1/3$: the sum is comparable to $L_h(K)$ and dominates the remainder as $t\downarrow0$. At the critical exponent each extra occupied octave contributes the same amount to (9). For $h<1/3$ we use the higher-order construction below instead of subtracting a remainder of the same order.

## 4. A scale fast enough to evade every fixed order

Fix any finite budget $m\ge4$, and let $L$ be the least even integer at least $m$. Use the signed functional
$$
 \Lambda f=2^{-L}\sum_{j=0}^L(-1)^j {L\choose j} f(-1+2j/L).
$$
It has total variation one and annihilates polynomials of degree below $L$. Its value at $r^L$ is $L!/L^L>0$ by the forward difference formula. Draw $r=-1+2j/L$ with probabilities $2^{-L}{L\choose j}$. Set $s=(-1)^j$ in one law and $s=-(-1)^j$ in the other. These are ordinary positive probability laws. Then $\mathbb E_+s f(r)-\mathbb E_-s f(r)=2\Lambda f$. Every polynomial in $s,r$ of total degree at most $m$ has the same expectation, since a differing monomial would need an odd power of $s$.

On a cell with variables $X,Y$ set
$$
 b_*=(\sin Y,\sin X),\quad F=\sin X,\quad D_*=b_*\cdot\nabla_{X,Y},
 \quad G=D_* F=\sin Y\cos X .
$$
Let $n=\lfloor\delta K\rfloor$ for a fixed small $\delta>0$ to be chosen depending on $m,h$ and the amplitudes. At the initial time take
$$
 b=B r n^{-h} b_*(nx,ny),\qquad
 w=A\cos y+C s n^{-h}\sin y\,G(nx,ny).
$$
The bounds on the initial field follow as in §3. Since the data are affine in $s,r$, all joint moments through $m$ agree, before or after translation averaging. The horizontal solution is the given field multiplied by $e^{-\nu n^2 s'}$ at time $s'$. Its nonlinearity is a gradient. In this paragraph $s$ denotes the random sign and we write $s'=t\tau$ for physical time. Introduce
$$
 d=\nu n^2 t\le\delta^2,\qquad
 \beta=B t n^{1-h},\qquad \zeta=1/n .
$$
For small enough $t$, $B(\delta/2)^{1-h}\le\beta\le B\delta^{1-h}$.

Write the vertical solution as $w_0+s w_1$ by linearity. Its high-start part is
$$
 w_1(t\tau)=C n^{-h}\operatorname{Im}\left(e^{iy} Z(\tau,nx,ny)\right),
$$
where, with $\nabla_\zeta=\nabla+i\zeta e_Y$, the exact complex equation on the cell is
$$
 \partial_\tau Z=d\nabla_\zeta^2 Z-\beta r e^{-d\tau}D_\zeta Z,\qquad
 D_\zeta=b_*\cdot\nabla_\zeta,\qquad Z(0)=G .
 \tag{10}
$$
The diffusion is nonpositive self-adjoint and the real-coefficient drift with its imaginary potential is skew-adjoint, so the cell propagators contract $L^2$. Also
$\|w_0(t\tau)-A\cos y\|_2\lesssim t n^{-h}+\nu t$
by the forcing on the stationary trial function $A\cos y$ and scalar contraction. This error tends to zero uniformly in all $r$ and all allowed viscosities.

For the shell input, horizontal modes never contribute, and vertical nonzero modes have indices in $(0,\pm1)+n\mathbb Z^2$. Thus only the two unit $y$ frequencies contribute. The part of $J$ odd in $s$ is the sum of the terms with one $w_0$ and one $w_1$. Replacing $w_0$ by $A\cos y$ costs $o(n^{-2h})$ uniformly by the preceding estimate, $\|w_1\|_2\lesssim n^{-h}$ and $\|b\|_\infty\lesssim n^{-h}$. The term with $\nabla P w_1$ paired with $b A\cos y$ vanishes by frequency. The other has the factor $-\sin y$ and taking its average against the vertical carrier gives $-\operatorname{Re}Z/2$ after the rapid variables are averaged. No shift by $\pm2$ aliases since $n>2$. The even part has equal expectation. Hence
$$
 \mathbb E_+J(t\tau)-\mathbb E_-J(t\tau)
 =-ABC n^{-2h} e^{-d\tau}
     \Lambda\left[r\operatorname{Re}\langle F,Z(\tau)\rangle_{\rm cell}\right]
     +o(n^{-2h}).
 \tag{11}
$$

We verify that the bracket after applying $\Lambda$ has nonzero leading coefficient, uniformly also after integration in $\tau$. Expand (10) in $\beta r$ through order $L-1$ by iterating the diagonal heat propagator. The coefficient at $j$ is the ordered simplex integral with $j$ insertions of $-e^{-d\tau'}D_\zeta$ and intervening shifted heat evolutions applied to $G$. These are finite Fourier sums continuous in $d,\zeta,\tau$ on $[0,1]^3$. The remainder in $L^2$ is $O_L(\beta^L)$ uniformly there: the residual of the truncated expansion is one further drift on its last coefficient times $(\beta r)^L$, bounded on finite Fourier support, and the exact propagator is contractive. This does not require convergence of a full infinite Taylor series.

After the additional factor $r$, the orders $0,\ldots,L-2$ are killed. At $d=\zeta=0$ the surviving order-$L-1$ coefficient in the bracket is
$$
 (-1)^{L-1}\frac{\tau^{L-1}}{(L-1)!}\frac{L!}{L^L}
 \langle F,D_*^{L}F\rangle,\qquad
 \langle F,D_*^L F\rangle=(-1)^{L/2}\|D_*^{L/2}F\|_2^2\ne0.
$$
The last claim follows by skew symmetry. If $D_*^j F=0$ for any $j\ge2$, pairing with $D_*^{j-2}F$ gives $D_*^{j-1}F=0$ and eventually $G=0$, which is false.

This limiting coefficient is nonzero at $\tau=1$ and has nonzero integral, with the same sign. The weights for the two integrals in (11) are $e^{-d\tau}$ and $e^{-d\tau}e^{-2d\zeta^2(1-\tau)}$ after including the common exponential. All coefficient functionals are continuous at $(0,0)$. Choose $\delta$ small so $d\le\delta^2$ and $\beta\le B\delta^{1-h}$ make the coefficient changes and the remainder after division by $\beta^{L-1}$ arbitrarily small when $\zeta$ is sufficiently small. Then let $t$ be sufficiently small to ensure $\zeta$ is small and to absorb the uniform little-oh in (11) using the **fixed positive** lower bound on $\beta$. This gives a gap at least $c_{m,h}K^{-2h}$ for $J$ and $c_{m,h}t K^{-2h}$ for $I,E$ with positive, possibly tiny constants. These estimates also bound risk from below for any smaller observation budget. Together with §§2–3 they prove the table.

This construction uses the positive-viscosity dynamics themselves. It does not require assuming convergence from a rough start to a particular Euler solution. A budget that grows as the time shrinks is a different question.

