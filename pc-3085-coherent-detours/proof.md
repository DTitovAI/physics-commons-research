# A coherent front with speed $2n/(2+n)$ and a Gaussian layer

Denis Titov · Independent researcher

## 1. Result and scope

[PC-3085](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3085) asks for **one** deterministic interacting finite-range Hamiltonian with ballistic one-particle dynamics and a slow many-body commutator front for stated local probes. Here is a construction on a decorated two-dimensional half-plane lattice, invariant under unit translations along its boundary. Every microscopic degree of freedom is a spin one half, with the same charge 0 or 1. No parameter of the Hamiltonian depends on filling or time.

At fixed $p=n\in(0,1)$ use the stationary state $\rho\propto e^{-\mu Q}$, $p=(1+e^\mu)^{-1}$, and take infinite volume first. For two specified local spin flips $A_0,B_m$ on the boundary put
$$
C_p(m,t)=\|[A_0(t),B_m]\|_\rho^2,\qquad
\|K\|_\rho^2=\operatorname{Tr}(\rho^{1/2}K^\dagger\rho^{1/2}K).
$$
Define
$$
\ell=1+2/p,\quad \sigma^2=4(2-p-p^2)/p^3,\quad
v=2/\ell,\qquad P_p=8p(1-p).
$$
Write $\Phi_{\rm G}$ for the standard normal distribution function. For each real $z$ we prove
$$
\frac{C_p(\lfloor vt+z\sqrt t\rfloor,t)}{P_p}
\longrightarrow
\Phi_{\rm G}\left(\frac{-\ell z}{\sigma\sqrt v}\right). \tag{1}
$$
The ratio tends to one on rays strictly inside the right front and zero outside. More precisely, for every $0<\theta<1$, the last integer $m\ge1$ with $C_p(m,t)\ge\theta P_p$ satisfies
$$
m_\theta(t)=vt-\frac{\sigma\sqrt v}{\ell}\Phi_{\rm G}^{-1}(\theta)\sqrt t+o(\sqrt t).
\tag{2}
$$
Contours for the norm itself use $\theta$ equal to the squared fraction. In particular $v=2n/(2+n)>0$ and $v\le n$. The zero-density one-particle spine has speed 2. The order of limits is essential. Neither the plateau nor convergence to it is uniform in $p$.

This is an engineered model with local conserved occupations as well as the total charge, and a coherent mobile sector. The signal is carried by the same hopping along the spine that is ballistic for one particle. The construction uses unbounded transverse room, and the probes are two different control-spin flips. It does **not** achieve the more restrictive single translation-invariant spin chain with $X,Z$ probes in the checker milestone. It also does not establish a universal law for generic chaotic chains.

## 2. The Hamiltonian

Spine vertices $s_i$, $i\in\mathbb Z$, lie on the boundary. Over the interval $(i,i+1)$ place two vertical columns $l_{i,k},r_{i,k}$ at heights $k=1,2,\ldots$ and horizontal offsets $1/3,2/3$. Every vertex has two mobile occupation spins. There are three separate static occupation spins $a_i,b_i,d_i$ at $s_i$, and two static spins $e_{i,k},f_{i,k}$ at the left vertex of each height. Static means that their occupation projectors commute with the Hamiltonian. Use the same letters for the projectors and, in each sector, for their eigenvalues. Set $c_{i,k}=e_{i,k}f_{i,k}$. The lattice has uniformly bounded decoration and coordination, independent of height.

Use the following **directed** edges, each with the indicated Boolean factor. Include the Hermitian adjoint of every hopping. The arrows only fix its matrix convention. Indices $i$ on the columns and $c$ are suppressed in the table.

| Edge | Factor | Matrix |
|---|---|---|
| $s_i\to s_{i+1}$ | $1-d_i$ | $U_i$ |
| $s_i\to l_1$ | $d_i$ | $U_i$ |
| $r_1\to s_{i+1}$ | $d_i$ | identity |
| $l_k\to l_{k+1}$ | $1-c_k$ | identity |
| $r_{k+1}\to r_k$ | $1-c_k$ | identity |
| $l_k\to r_k$ | $c_k$ | identity |

Here $U_i=X^{a_i}Z^{b_i}$ with ordinary two-by-two Pauli matrices acting on the **mobile channel index**. This prescription is a deterministic finite sum of local spin terms per vertex, since a function of a few binary occupations means its diagonal spectral expansion. At the first occupied cap the path turns from the left column to the right. Edges above this cap are disconnected from the spine by the missing two vertical bonds. Higher disconnected pieces need not be paths.

For precision the physical hopping is local in the spin tensor product. On each mobile vertex order its two spins as 1 then 2. Write $\sigma^+=|1\rangle\langle0|$, $\sigma^-=|0\rangle\langle1|$, $Z=1-2|1\rangle\langle1|$. On an arrow $u\to w$ of matrix $U$ and factor $b$ use
$$
b\sum_{\alpha,\beta=1}^2 U_{\beta\alpha}\,
\sigma^+_{w,\beta}
\left(\prod_{j<\beta} Z_{w,j}\right)
\left(\prod_{j>\alpha} Z_{u,j}\right)\sigma^-_{u,\alpha}
+\text{Hermitian conjugate}. \tag{3}
$$
Add $\sum_i d_i d_{i+1}$, a static nearest-neighbor interaction. The mobile hopping itself is conditional on occupations, including the routing and channel rotation. The explicit pair term gives connected energy 1 for adjacent static $d$ excitations with no mobile particles and cancels in the probe comparison. All supports have bounded physical diameter. $Q$ is the sum over **all** microscopic spins. Since every hop preserves number, $\rho$ is stationary. In finite volume it is the product state of equal independent occupation probabilities $p$, so the filling per microscopic spin is exactly $p$ also in the limit.

With one mobile particle and every other spin empty the spine is the ordinary nearest-neighbor line on each channel. Its dispersion $2\cos k$ has maximal speed 2, and the squared displacement from a localized spine site is $2t^2$, by Fourier differentiation. The one-particle sector also contains static modes. No ballistic claim for each initial vector is needed.

## 3. Exact reduction in each static sector

Use $A_0$ equal to Pauli $X$ on the spin $a_0$ and $B_m$ equal to Pauli $X$ on $b_m$. Neither changes the routing. Under the product law the first cap height $G_i=\min\{k:c_{i,k}=1\}$ is geometric on $1,2,\ldots$ with parameter $p^2$. All $G_i$ are finite almost surely. The active component is one line. Between $s_i$ and $s_{i+1}$ it has length
$$
L_i=1+2d_i G_i . \tag{4}
$$
A bypass with $d_i=0$ uses the direct bond regardless of the cap. With $d_i=1$ the route takes $G_i$ upward steps, one crossing and $G_i$ downward steps. These lengths are independent with mean $\ell$ and variance $\sigma^2$ above.

On the active line order the mobile spins by traversal from left to right, then by channel. For consecutive vertices (3) is exactly the Jordan–Wigner image of hopping between the stated modes, with the string consisting of the intervening spins of these two vertices. This argument is sectorwise and needs no nonlocal definition of the physical Hamiltonian. Once routing is fixed, the ordering is the same in the four sectors of the two probe bits. All other mobile components have identical dynamics in those sectors and cancel. The mobile state on the line is the free Fock fugacity state of filling $p$ in each mode.

[The switch comparison](echo.md) gives a precise statement and an infinite-volume justification. Write $W_t$ for the **scalar** free walk on the active line. Put $P$ on the sites through $s_0$ to the left, and $Q_+$ on the sites strictly after $s_m$ to the right, in path order. The distance between the nearest sites of the half-lines is
$$
D=1+\sum_{i=0}^{m-1}L_i .
$$
Set $T(t,D)=\|P W_t Q_+\|_{\rm HS}^2$. Conditionally on routing and the static control background, the normalized squared commutator is an average of terms $1-\operatorname{Re}d$ with
$$
|d|\le \exp[-4p(1-p)T(t,D)],\qquad
|1-d|\longrightarrow0\quad\text{uniformly when }\|P W_t Q_+\|_1\longrightarrow0 . \tag{5}
$$
Here $\|\cdot\|_1$ is trace norm. These estimates are independent of the other channel switches. They convert the geometry into a genuine many-body plateau instead of a single matrix element that vanishes by dispersion.

## 4. Free walk estimates on both sides of the cone

On the infinite path the matrix elements of $W_t$ have modulus $|J_j(2t)|$ at distance $j$, by Fourier transformation and the [Bessel generating function](https://dlmf.nist.gov/10.12). There are $j-D+1$ such pairs at each $j\ge D$ going from the right half-line to the left. Thus
$$
T(t,D)=\sum_{j\ge D}(j-D+1)J_j(2t)^2,\qquad
\|P W_t Q_+\|_1\le\sum_{j\ge D}(j-D+1)|J_j(2t)| . \tag{6}
$$

For each fixed $\delta>0$ the following are uniform in the indicated distances.

* If $D\ge2t+\delta\sqrt t$, shift the generating contour to radius $\exp(\eta)$ with $\eta=c t^{-1/4}$ and $c>0$ small depending on $\delta$. The modulus bound is $\exp(2t\sinh\eta-j\eta)$. The maximum exponent for $j\ge D$ is at most $-c'\,t^{1/4}$ for large $t$, since $2t(\sinh\eta-\eta)=O(c^3t^{1/4})$. The sum for trace norm costs the additional factor $(1-e^{-\eta})^{-2}$, hence tends to zero.
* If $D\le2t-\delta\sqrt t$, take $2t\le j\le 2t+c_0t^{1/3}$. On this interval $|J_j(2t)|\ge c_1 t^{-1/3}$ for all sufficiently large $t$ by the [turning-point expansion, DLMF 10.19.8](https://dlmf.nist.gov/10.19#E8). Indeed the leading term is $2^{1/3}j^{-1/3}\operatorname{Ai}(-2^{1/3}(2t-j)/j^{1/3})$ and one can take $c_0$ small since $\operatorname{Ai}(0)>0$. The estimate is uniform on a compact interval of the scaled parameter, also following from [DLMF 10.20.4](https://dlmf.nist.gov/10.20#E4). There are order $t^{1/3}$ terms of multiplicity at least $\delta\sqrt t$. Thus $T(t,D)\ge c_2\delta\,t^{1/6}\to\infty$.

By (5), conditionally on each static background the normalized response is uniformly close to 1 behind this window and uniformly close to 0 ahead. This holds for every fixed positive filling strictly below one. No monotonicity of Bessel functions or commutator profiles is assumed.

## 5. Fluctuations, rays and last contours

From (4), $\mathbb E G_i=p^{-2}$ and $\mathbb E G_i^2=(2-p^2)/p^4$. Hence $\mathbb E L_i=\ell$ and $\operatorname{Var} L_i=\sigma^2$. These formulas also explain the mechanism. A diversion is entered with probability $p$, and once entered the first available turn takes a mean $p^{-2}$ steps in height. Thus the *average excess length* per longitudinal bond is $2/p$ even though most bonds are direct at low filling.

For $m=\lfloor vt+z\sqrt t\rfloor$ the ordinary independent central limit theorem gives
$$
(D-2t)/\sqrt t\ \Longrightarrow\ \ell z+\sigma\sqrt v\,\mathcal N(0,1).
$$
Average the preceding uniform response bounds outside $|D-2t|\le\delta\sqrt t$, using $0\le 1-\operatorname{Re}d_s\le2$ inside. Pass to the limit and then send $\delta\downarrow0$ to prove (1). The argument is unchanged if $z$ is replaced by any sequence converging to $z$. The law of large numbers gives the fixed rays. Bounded separations also give the inside value by dominated convergence.

For completeness, an isolated large commutator farther out could spoil the **last** contour. It cannot do so here. For any sequence $t\to\infty$ with $(m-vt)/\sqrt t\to+\infty$, the event $D\le2t+\sqrt t$ has probability tending to zero by Chebyshev since $\operatorname{Var}D=m\sigma^2$ and $(\ell m-2t-\sqrt t)/\sqrt m\to+\infty$. Thus the normalized response tends to zero along every such sequence. At each fixed time it tends to zero as $m\to\infty$ by $D\ge m+1$ and (6). For $z$ just below the claimed coefficient of $\sqrt t$ in (2) the limiting response is above $\theta$. No subsequence farther out by a fixed positive multiple of $\sqrt t$ is possible, by extracting a convergent scaled offset or one tending to positive infinity. This proves (2).

## 6. Interpretation

[Chen, Lucas and Yin, Section 11.1.3](https://arxiv.org/abs/2303.07386) highlight the conflict between a fast one-particle walk and a conjectured slow late-time front. See also [Chen, Gu and Lucas](https://arxiv.org/abs/2007.10352). Our result concerns the existence version for a particular Hamiltonian. All apparent random lengths arise from the grand-canonical trace over conserved physical spins. There is no average over Hamiltonians or over independently redrawn gates in time. This distinction allows an exact coherent determinant calculation.

The model does not reproduce every proposed mechanism. The control flips have a vanishing unnormalized signal as $p\downarrow0$ and are not themselves ballistic single-particle creation operators. The empty-background **mobile** sector is ballistic along the measured direction. The speed computed here is for the two stated probes, with the true squared-commutator plateau, and need not be a maximal velocity over all probes.
