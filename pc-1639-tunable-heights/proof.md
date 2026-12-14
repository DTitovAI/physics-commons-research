# Height windows and a saturated split in the forced rotating Boussinesq equations

We study a particular physical mechanism in [PC‑1639](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1639). There is a monochromatic drive, dissipation on all modes, and an unbounded set of allowed sidebands. We derive a local onset, show it is the loss of linear stability in the selected wave channel, and continue to a nonlinear branch with persistent simultaneous transfer to larger and smaller scales. The proof uses the full equations, without a Fourier cutoff. The solutions have two spatial phases and the conclusion concerns coherent transfer. The critical surface for statistically selected turbulent states remains open.

## 1. Parameters, forcing and observable

Use unit forcing wavenumber and the periodic box of horizontal periods $2\pi L,2\pi L$, $L$ a positive integer, and height $H$. Normalize integration by volume. Let $X=(v,b)$ denote a divergence-free velocity and buoyancy divided by the buoyancy frequency. All fields have zero spatial mean. With $e_3$ vertical use
$$
 \begin{aligned}
 \partial_t v+v\cdot\nabla v+F e_3\times v+\nabla p
      &=\rho F b e_3-\gamma v+\nu\Delta v+g_v,\\
 \partial_t b+v\cdot\nabla b&=-\rho F v_3-\gamma b+\nu\Delta b+g_b.
 \end{aligned}                                                       \tag{1}
$$
Thus $2\Omega=F$, $N=\rho F$, $\rho=4+2^{1/5}$, $\gamma>0$, with equal viscosity and scalar diffusivity. Take
$$
 K=(1,0,0),\quad e_P=(e_3,i)/\sqrt2,\qquad
 g=J e_P e^{i(K\cdot x+\rho Ft)}+\text{complex conjugate},\quad J>0. \tag{2}
$$
This is a pump at its natural wave frequency with mechanical and buoyancy forcing. For each sweep of height the identical prescribed force, drag, horizontal periods, rotation, stratification and viscosity are used. In particular there is no direct forcing of any daughter. A coefficient of modulus $a$ times a unit polarization together with its conjugate has energy $|a|^2$, with energy density $(|v|^2+b^2)/2$.

The limit is $F\to\infty$, integer $L\ge F$, $\nu\downarrow0$, with the sufficient rate $\nu\ge F^{-1/50}$. The prescribed velocity scale $J/\gamma$ is fixed, so the forcing-scale viscous Reynolds number diverges, the two Rossby/Froude numbers decrease in fixed ratio, and the horizontal scale separation grows. Linear drag does not vanish. If only the pump is present the exact amplitude is $P_0=J/(\gamma+\nu)$ at every height.

For a band with no forcing, define its input as the space-averaged scalar product of the band field with the projected negative advection of $X$. Positive means energy enters the band. The linear wave part preserves energy at each wavevector. We also check kinetic input separately for the lowest horizontal band. No conclusion about an inertial-range power law is implicit in a band input.

## 2. Result

Set
$$
 \begin{gathered}
 d=\rho-1,\quad m_*^2=\frac{2\rho-1}{\rho(\rho-2)},\quad
 h=(1+m_*^2)^{-1/2},\quad b_* =m_*h,\\
 B=\frac{m_*(\rho^2-1)}{d(1+m_*^2)^2},\qquad
 c=\frac{m_* b_*}{2\sqrt2}(1-1/d),\qquad C=d c^2 .
 \end{gathered}                                                      \tag{3}
$$
All are positive and $0<m_*<1$. Choose fixed $J>\gamma^2/\sqrt C$ and a positive integer $j$. Use a bounded scaled height displacement $u$,
$$
 \frac{2\pi j}{H}=m=m_*+u/F,\qquad q=(0,1/L,m),\qquad s=K-q .
$$
The pump has a pair of resonant daughters $q,s$ in the limit at $u=0$. Define
$$
 D=Bu/2,\qquad u_*=\frac{2}{B}\sqrt{CJ^2/\gamma^2-\gamma^2}.
$$
Consider real solutions periodic in each of the two phases
$$
       \xi=K\cdot x+\rho Ft,\qquad \zeta=q\cdot x+(F+\sigma)t,       \tag{4}
$$
with a bounded, freely determined frequency correction $\sigma$. Within the branch constructed below, for any fixed $U>u_*$ and all sufficiently large $F$, there are two endpoints $u_-(F),u_+(F)$ in $[-U,U]$ satisfying
$$
            u_\pm(F)=\pm u_*+O(\nu+F^{-1/40}).
$$
Between them there is an exact smooth non-pump solution of (1)–(4). The branch joins the pump at the endpoints and is unique up to the $\zeta$ shift in a neighborhood of the limiting branch. On compact subsets of the interior,
$$
 \begin{aligned}
 \sigma&=D+o(1),\\
 |\hat X_q|^2 &= y+o(1),\quad
 |\hat X_s|^2=d y+o(1),\quad |\hat X_K|^2=(\gamma^2+D^2)/C+o(1),\\
 y &= \frac{\sqrt{C J^2-\gamma^2D^2}-\gamma^2}{\rho C}>0 .
 \end{aligned}                                                      \tag{5}
$$
The energy outside these three real mode pairs vanishes, even with any fixed polynomial frequency weight. No bounded analytic two-phase branch with these limiting frequencies and daughter amplitude bounded below persists on the exterior compact sets. This qualification uses a uniform bound in the analytic norm specified below. It is not an exclusion of other states of (1).

On the nonlinear branch the mean nonlinear input to $|k_h|<1/2$ tends to $2\gamma y$. So does the input to $|k|<(1+m_*)/2$. The input to $|k|>(1+\sqrt{1+m_*^2})/2$ tends to $2\gamma d y$. This is a split by total wavenumber as well as an excursion to arbitrarily small **horizontal** wavenumber. The latter does not mean arbitrarily small total wavenumber. At the low leg, even the kinetic input alone tends to $2\gamma y$. The mean power into the two daughters splits in the ratio $1:d$. The fraction of the **whole** input reaching the low band is
$$
        \frac{y}{(\gamma^2+D^2)/C+\rho y}+o(1).                     \tag{6}
$$
At the center it is $(1-\gamma^2/(J\sqrt C))/\rho$. In the limit the low input vanishes linearly at the two edges. The exact nearby finite-$F$ branch has the same simple onset in its squared amplitude.

At fixed $F$ the window is
$$
 \frac{2\pi j}{m_*+u_+(F)/F}<H<\frac{2\pi j}{m_*+u_-(F)/F}.           \tag{7}
$$
For any fixed finite number of consecutive $j$ these are disjoint for large $F$. The profile equations are identical at identical $m$ for every $j$. The repetition in height uses different vertical harmonics, including periodic repetition of a smaller vertical cell. It gives many access windows for this mechanism, not a proof that total turbulent flux must vanish between them.

## 3. Polarizations and coefficients

On a nonvertical vector $k$, put $a=|k_h|/|k|$, $b_z=-k_3/|k|$, $\hat r=k_h/|k_h|$,
$T=b_z\hat r+a e_3$, $Y=e_3\times\hat r$. Write the latter horizontal vectors in three dimensions. In the coordinates of $(T,Y,b)$ the projected linear part divided by $F$ sends $(x,y,z)$ to $(b_z y+\rho a z,-b_z x,-\rho a x)$. Its eigenvalues are $0,\pm i w$,
$$
      w=\sqrt{b_z^2+\rho^2 a^2},\qquad
      e_+(k)=(T+i b_z Y/w,\ i\rho a/w)/\sqrt2 .
$$
The other wave is its conjugate. At vertical $q$ use the positive polarization $e_Q=(e_1+i e_2,0)/\sqrt2$, with a continuous phase choice on nearby $q$. At $s=(1,0,-m_*)$ use $e_S=(b_* e_1+h e_3+i b_*e_2/d,\ i\rho h/d)/\sqrt2$. Indeed $w(s)=d$ is exactly (3). Differentiate $w(1,0,-m)$ at $m_*$ to get $-B$. Hence
$$
 F(w(q)-1)=O(F/L^2),\qquad
 F(w(s)-d)=-Bu+O(F^{-1}+F/L^2).                                     \tag{8}
$$
The three complex amplitudes are called $P,Q,S$. For distinct inputs $p,r$ and output $p+r$ the projected advection coefficient on a unit vector $e$ is
$$
 -i\,\bar e\cdot
       \{(v_p\cdot r) X_r+(v_r\cdot p)X_p\} .
$$
Conjugate both polarization and wavevector sign for a negative input. With the limiting vectors, the coefficients after removing $-i$ are
$$
 \begin{array}{c|c|c}
 \text{output}&\text{inputs}&\text{coefficient}\\ \hline
 Q& P,\bar S & m_* b_*(1-1/d)/(2\sqrt2)=c\\
 S& P,\bar Q & [h(1+\rho/d)-m_* b_*(1-1/d)]/(2\sqrt2)=d c\\
 P& Q,S & h(1+\rho/d)/(2\sqrt2)=\rho c .
 \end{array}                                                        \tag{9}
$$
In particular $c$ does not disappear as $|q_h|\to0$. It is necessary to keep the buoyancy part of the scalar product. The three coefficients satisfy energy conservation. The limiting projected equations read
$$
 \gamma P+i\rho c QS=J,\quad
 (\gamma+i\sigma)Q+i c P\bar S=0,\quad
 (\gamma+i(Bu-\sigma))S+i d c P\bar Q=0 .                            \tag{10}
$$
Their justification as a limiting system for the full equations follows next.

## 4. Removing all other modes, including the vortical ones

Use the nonzero profile indices $(n,l)\in\mathbb Z^2$ of (4). Their physical wavevectors are $k_{nl}=nK+lq$. Their lengths are comparable to $M=|n|+|l|$ uniformly for large $F$ on bounded $u$. Unlike a small horizontal wave number, a vanishing **total** length would spoil this uniformity. The zero-mode equation vanishes by incompressibility and the zero mean. The Fourier divisor on the branch $\tau=0,\pm1$ is
$$
     \gamma+\nu |k_{nl}|^2 + i\{ F(n\rho+l-\tau w(k_{nl}))+l\sigma\}. \tag{11}
$$
Remove just the three positive wave polarizations at $(1,0),(0,1),(1,-1)$ and their conjugates. On the complement the following unperturbed gap holds at $m=m_*$ and $1/L=0$:
$$
          |n\rho+l-\tau w(n,0,l m_*)|\ge c_0 M^{-19}.                 \tag{12}
$$

Indeed the slow branch follows from the algebraic norm of $n\rho+l$. For the two wave branches the polynomial
$$
   P(X)=((nX+l)^2-X^2)n^2 X(X-2)
                   +((nX+l)^2-1)l^2(2X-1)
$$
has degree at most four and integer coefficients of size $O(M^4)$. When $n\ne0$ the leading coefficient is $n^2(n^2-1)$ and for $n=\pm1$ the cubic coefficient is $2nl+2l^2$. The only candidates for identity are $n=\pm1$, $l=0,-n$, or $n=0$, $l=\pm1$. Direct substitution verifies these, with just the indicated resonant sign and a uniformly separated opposite sign. Since $\rho$ is an algebraic integer of degree five by Eisenstein on $X^5-2$ and translation, any other polynomial has $|P(\rho)|\ge c M^{-16}$ by multiplying by its four other conjugates. Divide by $\rho(\rho-2)(n^2+l^2m_*^2)$ and then use $|n\rho+l|+w\le C_0 M$. This gives (12). The lower bound is deliberately conservative.

**Extension in density and rotation.** The same two results, including the linear test, hold for almost every fixed real $\rho>2+\sqrt3$. The cutoff ensures $m_*<1$. On any compact interval in this range remove the countable set of roots of the nonzero gap polynomials and the linear forms $nX+l$. For each remaining nonconstant polynomial of degree $a\le4$, the set where its modulus is below $M^{-12}$ lies within distance $M^{-12/a}$ of one of its complex roots. This follows by factoring and using that the absolute leading coefficient is at least one. At most $8M^{-3}$ of real length is covered per polynomial. A nonzero constant needs no exclusion. There are $O(M)$ polynomials and linear forms per shell. The sum of these lengths over shells is finite. The measure of the union beyond shell $m$ therefore goes to zero as $m$ grows. Almost every ratio fails the bound on only finitely many shells, which can be absorbed by decreasing its own positive constant. The same division as above gives a gap of order at least $M^{-15}$, more than needed for (12). Exhausting the range by countably many compact intervals proves the assertion. Constants and the required size of $F$ need not be uniform in $\rho$.

Let $\mathcal L_\perp^{-1}$ denote the inverse of (11) on the complement. On bounded $\sigma,u$,
$$
             \sup_{n,l} M\|\mathcal L_\perp^{-1}(n,l)\|
                              \le C_1 F^{-1/40}=:\delta_F .          \tag{13}
$$
For $M\le F^{1/22}$ the perturbation of the imaginary part from its limiting expression times $F$ is $O(1+M)$ by smoothness of the normalized wave frequency. The gap dominates and $M^{20}/F\le F^{-1/11}$. For larger $M$, the real part gives $C/(\nu M)\le C F^{-1/22+1/50}$. These powers imply (13). Spectral projections are smooth uniformly in direction, even at a vertical vector. One can use the projection polynomials in the skew wave matrix and $w^{-1}$ on the divergence-free space. For a varying plane one can first project the velocity with the physical Leray matrix on each mode.

The estimate persists with any fixed finite number of derivatives in $u,\sigma$. In fact each differentiated divisor term is bounded by $C(M+1+\nu |k|^2/F)$ for first derivatives and the same bound suffices at higher fixed order. Its quotient by the divisor is bounded by (13) and the real part bound. Derivatives of the projections are bounded. These estimates also give differentiability as operators by using one further derivative in Taylor's formula. The six removed polarizations can be chosen smoothly near their limiting directions.

For fixed $a>0$ let $\|Z\|_a=\sum e^{aM}|Z_{nl}|$. This is a Fourier algebra, and shrinking $a$ controls all fixed physical derivatives. Write $U$ for the six carrier coefficients, $Y$ for the complement. Write $B_v(X_1,X_2)$ for the projected negative divergence of the tensor transporting $X_2$ by the velocity of $X_1$. The complement equation is
$$
 Y=\mathcal L_\perp^{-1}\Pi_\perp B_v(U+Y,U+Y).
$$
Here the derivative acts on the **output**. It costs $C M$, precisely canceled in (13). The bilinear norm on the right is at most $C_a\delta_F$. For any fixed bound on the three complex amplitudes the map is a contraction on a ball $\|Y\|_a\le C_a'\delta_F$. Moreover any bounded solution on the complement with a fixed norm budget lies there after enlarging the constant. The solution is real under conjugation symmetry, real analytic in the amplitudes and smooth in the parameters. Its norm and derivatives of every fixed finite order are $O(\delta_F)$ by differentiating the contraction. The same argument can be made on full vector components with the projections included in its right side.

Substitution in the remaining six equations gives (10) plus errors of size $O(\nu+\delta_F)$ in each fixed $C^r$ norm on compact parameter and amplitude sets by (8)–(9). This proves an algebraic reduction from the **untruncated** system for these profiles. It does not discard the vortical modes from the equations. All resulting profiles give exact physical solutions, with pressure recovered from the longitudinal momentum equation.

## 5. The two thresholds and the nonlinear branch

The free shift of $\zeta$ acts by $(P,Q,S)\mapsto(P,e^{i\theta}Q,e^{-i\theta}S)$. Take $Q=r$ real, first allowing either sign. Put $y=r^2$. Solve the pump and $S$ equations first. At the limit their solution is
$$
  S=\frac{-i d c P r}{\gamma+i(Bu-\sigma)},\qquad
  P=\frac{J}{\gamma+\rho C y/(\gamma+i(Bu-\sigma))}.
$$
The linear system is invertible since the denominator has positive real part. It remains invertible under the above small perturbation on compact neighborhoods of these solutions by the implicit function theorem. The exact $P$ is even in $r$, the exact $S$ odd. The $Q$ residual is odd and divisible by $r$, with smooth remainder in $y$ through zero. For example use the analytic dependence on the amplitudes and the uniform contraction on their complexified real coordinates locally. Alternatively smooth even functions of $r$ have derivatives in $y\ge0$ through every fixed order by Taylor expansion, with uniform estimates from finitely many more $r$ derivatives. The shift by $\pi$ gives the parity also after eliminating the complement. At $r=0$ the exact solution of the first two equations is the pure pump, with $Y=0$ by incompressibility.

Multiply the divided $Q$ equation by $\gamma-i(Bu-\sigma)$. In the limit it becomes
$$
       (\gamma+i\sigma)(\gamma-i(Bu-\sigma))-C|P|^2=0.
$$
The imaginary part has derivative $2\gamma$ in $\sigma$, giving $\sigma=D$. After this substitution and multiplication of the real part by the positive factor $|\gamma+\rho C y/(\gamma+iD)|^2/C$, the remaining equation is
$$
       G(u,y)=\gamma^2(\gamma^2+D^2)/C
                          +2\gamma^2\rho y+\rho^2 C y^2-J^2=0.       \tag{14}
$$
The exact two steps yield the same equations with $C^1$ errors $O(\nu+\delta_F)$, since the required derivatives in the reduction are available. In particular $\partial_y G$ is uniformly positive on $y\ge0$ on the chosen compact set. At $y=0$ the two limiting zeros in $u$ are simple. For finite large $F$ there are exactly two nearby zeros on $[-U,U]$ and the value at zero amplitude is negative between them. Choose the upper $y$ budget large enough that the limiting residual is positive there. This gives the unique local positive root between the endpoints and simple vanishing of $y$ at the edges. There is no such root outside. Compactness of bounded carrier coordinates and (13) exclude any exterior sequence with a nonvanishing daughter and bounded profile and shift satisfying the same ansatz. Equation (14) gives (5). 

The time dependence of each mode in (4) is a pure phase. Thus each unforced pair has nonlinear input $2(\gamma+\nu|k|^2)|\hat X_k|^2$ exactly. The complement has vanishing energy and dissipation by its analytic norm. The wave $q$ tends to a horizontal velocity with zero buoyancy. Its kinetic input tends to the whole low input since its projected advection is bounded and the buoyancy coefficient tends to zero. The same conclusion holds for the low-band sum by absolute convergence. These facts give (6) and all band statements. The three total band energies are stationary in time. A uniform choice of the two phases, translating the drive along with the field, also gives a space-time stationary law for the jointly translated forcing and solution. No stability under arbitrary three-dimensional disturbances or selection by generic initial data has been assumed.

## 6. Mechanical forcing only and a tilted horizontal target

**No buoyancy forcing is necessary.** Replace (2) by
$$
        g=\sqrt2 J (e_3,0)e^{i(K\cdot x+\rho Ft)}+\mathrm{c.c.}       \tag{17}
$$
with unchanged $J$. Its coefficient is $J$ on each of the two pump polarizations. The exact pure pump now has one more term of amplitude
$P_- = J/(\gamma+\nu+2i\rho F)$ on the negative polarization at $K$ and its conjugate at $-K$. This is exact because the wave velocity is entirely vertical and the pump is independent of height. Add this known $O(F^{-1})$ field to the right hand side of the complement fixed point. The same contraction and derivative bounds hold, and the solution at $r=0$ has exactly this extra field. All reduced equations retain the stated error bounds. Extra work at $K$ is $o(1)$ on the branch. In the linearized ladder every pump coefficient changes by $O(F^{-1})$ with coupling norm change $O((1+|m|)/F)$. Hence both linear claims still hold. The normalization keeps the resonant forcing coefficient fixed across the two experiments, not their total applied force norms.

**Horizontal target direction.** More generally use $q=(p_1,p_2,m)$ where $p$ is a horizontal lattice vector with $|p|\le C_2/F$. Both zero and nonzero $p$ are allowed. Use a smooth choice of the wave vector polarization locally near the vertical direction, obtained by projecting $e_Q$ onto the simple wave eigenspace and normalizing. In (8) the detuning of $s$ changes to
$$
             F(w(s)-d)=-B(u+m_* Fp_1)+O(F^{-1}).
$$
Indeed the corresponding ratio of vertical to horizontal length is $m/|e_1-p|=m_*+u/F+m_*p_1+O(F^{-2})$. Everywhere in the limiting formulas replace $u$ by $u+m_*Fp_1$. This is a bounded recentering and the estimates on normalized directions in Section 4 remain valid. In particular the interval midpoint in the original scaled variable shifts by $-m_* Fp_1$ to leading order. For the necessary condition (16) with $|p|=O(1/F)$, either sign of the long wave is possible, giving
$$
     \min_{\pm}|F(|m|-m_*)\pm m_* Fp_1|\le u_*+o(1).
$$
This follows by the same projection proof, using conjugation to replace $p$ by $-p$ for the other sign. This formula indicates why exclusion claims for $p=o(1/F)$ should not be extrapolated to larger horizontal wave numbers.

Allowing the long horizontal wave to change direction leads to [a branch at every sufficiently large height](heights.md). This companion result works for every fixed $\rho>2+\sqrt3$. See [the linear test](linear.md) for the lattice-resolved growth test, [checks](audit.md) for finite computations, and [sources](sources.md) for scope and prior work.
