# Fixed-density corrections through a fast conversion pulse

Denis Titov · Independent researcher

[PC-6707](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6707) asks how increasing the volume affects one-body flavor observables in an inhomogeneous unstable gas. We give a **partial result** for a specified forward-scattering wave-packet spin model. It has a lepton-number crossing, three-dimensional streaming and interactions, and an exactly prescribed time of nonlinear turnover. The angular distribution and packet kernel are idealized. The conclusions concern finite times in interaction units. They do not determine the correction in a particular supernova profile.

## Results

Fix the microscopic spacing $a=2\pi/M$ for **any** integer $M\ge 10$ and take cubic periodic boxes of side $L=2\pi l$ with $l$ tending to infinity through integers. Use the initial data below with any fixed pulse age $T>0$.

* In each angular bin, the signed one-body occupation error and the squared coherence-amplitude error (many-body minus factorized) converge locally uniformly in time to real analytic functions. Each is nonzero except at isolated times. On every fixed interval of positive length about the nonlinear mean-field peak, each error has supremum and RMS of order $\Theta(1)$ **in box size**, with finite-volume remainder $O_\alpha(L^{-\alpha})$ for any $0<\alpha<1$. The constants can be very small. Local complex coherence or its phase-matched spatial Fourier mode also shows a nonzero limiting error. A spatial average of the complex wave without phase matching vanishes.
* As a separate comparison across physical models, take the dense-packet limit $\epsilon=a^3/(2B)\downarrow0$ **after** the volume limit at fixed angular multiplicity $B$. For both observables the error is $\epsilon$ times a specified response plus $o(\epsilon)$ uniformly on compact time intervals. The response is nonzero in every such peak window of positive length. At the precise mean-field peak the same order holds for all ages outside a discrete set, also for the difference of the two peak heights. The many-body turnover in this regime is within $O(\epsilon)$ of the mean-field one. See [the derivation and hypotheses](response.md).

[Small perturbations](robustness.md) include splitting each direction into several nearby streams and initial rotations depending on all three coordinates.

The second assertion is included to distinguish persistence in volume from a large absolute discrepancy. Neither parameter is a numerical mesh.

## 1. Occupied modes and normalization

Use units of inverse self-interaction rate for time, light speed one, and the corresponding length unit. One may take the rate to be $\sqrt 2 G_F n$ for total number density $n$, with the flavor-spin normalization fixed by (1). At each initial point of $a\mathbb Z^3$ modulo $L$, put one spin for each direction
$$
 v_{s,h}=(\tfrac45\cos(2\pi h/B),\tfrac45\sin(2\pi h/B),s\,\tfrac35),
 \quad s=\pm1,\quad h=0,\ldots,B-1 .
$$
Take $B=4$ for eight distinct directions. The arguments also work for any fixed $B\ge3$. These are distinct occupied modes. Their positions $x_i(t)=x_i(0)+v_it$ stream on the torus. The number per interaction volume is $2B/a^3$ throughout the box limit. Use a nonnegative normalized kernel
$$
 K(x)=\prod_{d=1}^3 k(x_d),\qquad k(r)=\frac2\pi
 \left(\frac{\sin 2r}{2r}\right)^2,\qquad
 K_L(x)=\sum_{m\in\mathbb Z^3} K(x+Lm)
$$
with removable values filled in. The kernel has integrable tails. It can be written as the squared modulus of a separable packet. We prescribe it as the spatial interaction, with no assertion of a unique physical packet shape.

For swap $P_{ij}=(1+\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j)/2$, define
$$
 H(t)=\sum_{i<j} J_{ij}(t)P_{ij},\qquad
 J_{ij}=\epsilon(1-v_i\cdot v_j)K_L(x_i(t)-x_j(t)),\qquad
 \epsilon=\frac{a^3}{2B}. \tag{1}
$$
This is the moving-spin forward term up to the stated units and scalar shifts. Compare [Laraib and Richers, Eqs. (2)–(3)](https://arxiv.org/abs/2507.02040). We change the spatial kernel, geometry and sequence of boxes. We omit vacuum mixing, collisions, momentum transfer and external matter gradients. The many-body state starts as a pure product. For Bloch vectors $S_i$ of individual spins, occupation is $(1+S_i^z)/2$ and the complex coherence can be taken as $(S_i^x+iS_i^y)/2$ (lower off-diagonal entry). Factorization gives
$$
             \dot S_i=\left(\sum_j J_{ij} S_j\right)\times S_i . \tag{2}
$$
In particular there is no extra two in (2). A single swap bond of weight $J$ gives infinitesimal rotation $J S_j\times S_i$.

The Fourier transform with phase $e^{-i\xi r}$ is $\widehat k(\xi)=(1-|\xi|/4)_+$. Thus for **any shifts** of the streaming lattices the convolution against a constant is exact using the weight $a^3$ per direction, and against the spatial wave $e^{-ix_3}$ it gives that wave times $c=3/4$. Indeed periodize first and sum the finite Fourier series on the lattice. The reciprocal copies are at multiples of $M$ away and outside the support, even after shifting by the wave number. The row sums of $J$ equal one and $\max_{ij}J_{ij}\le C\epsilon$ uniformly. The self term has zero angular factor.

## 2. A seeded instability with known saturation time

Write the transverse Bloch component as $e^{-ix_{i,3}(t)}w_s(t)$ and the longitudinal one as $s u(t)$, with $w_+=p+iq$ and $w_-=p-iq$. In this section $q$ is real. The signed flavor excess per direction relative to total density is $s u(0)/(2B)$ at preparation. In particular there is a crossing. The phases vary across the box even though the occupations start homogeneous. The azimuthal mean vanishes in velocity space. With $v=3/5$, same-ring and opposite-ring weights are $D=(1-v^2)/2$ and $A=(1+v^2)/2$. Put
$$
 b=v^2+cD=v=3/5,\qquad \gamma=cA=51/100 .
$$
For the positive ring the longitudinal field is $-v^2u$, and the transverse field in the rotating coordinates is $c(Dw_++Aw_-)$. The derivative of the spatial phase adds $ivw_+$ to $\dot w_+$. Thus
$$
 \dot p=-[b(1-u)+\gamma u]q,\quad
 \dot q=[b(1-u)-\gamma u]p,\quad
 \dot u=2\gamma pq .                                      \tag{3}
$$
The opposite ring gives the conjugate and the opposite longitudinal derivative. The unstable eigenvalue at the north/south background is $\gamma$, in self-interaction units and independent of a vacuum scale.

Choose the initial product spinors from the following unit Bloch vectors at $t=0$. For $s_0=\gamma(t-T)$ and $d=\gamma+b\cosh(2s_0)$, set
$$
 p=\frac{2\sqrt{b\gamma}\cosh s_0}{d},\qquad
 q=\frac{2\sqrt{b\gamma}\sinh s_0}{d},\qquad
 u=1-\frac{2\gamma}{d}.                                  \tag{4}
$$
These satisfy (3) by differentiation and have $p^2+q^2+u^2=1$. For large fixed $T$ the initial transverse seed is of order $e^{-\gamma T}$. It grows into a nonlinear pulse with strict nondegenerate minimum $u(T)=(b-\gamma)/(b+\gamma)=3/37$. Both the occupation change and the coherence modulus have a strict nondegenerate maximum at $T$. Thus the limit probes a freely chosen nonlinear conversion time. The single spatial wave and pendulum mechanism have precedents, see [Fiorillo and Raffelt](https://arxiv.org/abs/2601.15372). The symmetry here reduces the mean field to two rings. No such reduction to two collective spins is made on the many-body side.

## 3. Local limits at fixed physical density

For an operator $F$ put $\delta_j(F)=\sup_U\|[U_j,F]\|$ over single-spin unitaries. Evolve a final one-site operator $F_i$ backwards from time $t$ to time $s$ with (1). The influences $d_j(s)$ obey
$$
 d_j(s)\le 2\|F_i\|\,1_{i=j}
       +3\int_s^t\sum_k |J_{jk}(r)|(d_j(r)+d_k(r))\,dr .       \tag{5}
$$
Indeed differentiate the commutator, remove its homogeneous evolution by unitarity, and bound $[[U_j,P_{jk}],F]$ termwise using the three Pauli products. The bound on a product commutator uses the two single-site commutators. This proof works for any restricted set of bonds too.

On a fixed time horizon $H_0$ the matrix of the integral bound has uniformly bounded row and column sums. The moments
$$
 \sup_{r\le H_0,j}\sum_k |J_{jk}(r)|(1+\mathrm{dist}(x_j(0),x_k(0)))^\alpha
$$
are bounded for $0<\alpha<1$, by unfolding the periodic kernel, using bounded velocities and $k(r)\le C/(1+r^2)$. Use torus distance in a box. Multiplicativity of the weight as an inequality along paths and iteration of (5) give $\sum_j(1+\mathrm{dist}(x_i(0),x_j(0)))^\alpha d_j(s)\le C_{H_0,\alpha}\|F_i\|$. Bounds are uniform for $M\ge10$.

Compare to evolution using just unperiodized internal bonds in a cube of radius $R<L/4$ around $i$. Leave the exterior to evolve separately. Duhamel bounds the effect of removed or changed edges by a constant times the time integral of their absolute weights times the sum of endpoint influences under the restricted evolution. For each internal site within radius $R/2$, missing edges and additional periodic images have total weight $O(R^{-\alpha})$ by the unfolded moment. Other internal sites have summed influence $O(R^{-\alpha})$ and bounded incident weight, and exterior influence is zero. This proves an $O(R^{-\alpha})$ error. Comparing two boxes through that common cube proves the claimed limit and rate, taking $R$ a fixed fraction of the smaller side. The argument applies to a fixed number of observed sites by summing the initial influences.

The time dependence of the limiting one-site expectations is real analytic. Around every real time $t_0$ the complex couplings are analytic with a common bound $\sup_j\sum_k |J_{jk}(z)|\le C$ on $|z-t_0|\le1$, using the entire sinc with bounded imaginary argument and its summable decay. In the commutator series on the short segment from $t_0$ to $z$, each bond meets the current support and adds at most one site. The norm at order $r$ is at most
$$
 \|F_i\|(2C)^r r!\,|z-t_0|^r/r!.
$$
The real-time state at $t_0$ is a norm-one functional. This gives a common bounded analytic disk, so convergence on the real interval gives analytic convergence on smaller disks by normal families. The proof does not continue a single short-time series to the peak without this step.

Translation of initial lattice labels accompanied by a global flavor rotation about the third axis preserves (1) and the initial pattern. Thus in each direction the phase-removed coherence is spatially constant and the occupation itself is spatially constant. This identifies a tagged expectation with the respective spatial Fourier observable. Bloch components at real times are real analytic, so the same is true of squared coherence.

## 4. A defect that survives the volume limit

For unit initial vectors $S_i$ the coefficient of $t^2$ in the difference of the exact and factorized Bloch vectors is
$$
 D_i^{(2)}=\sum_{j}J_{ij}(0)^2
               \frac{1-S_i\cdot S_j}{2}(S_j-S_i).              \tag{6}
$$
The first derivatives coincide. Terms with $\dot J$ cancel. In the double commutator a second, different bond either commutes or meets the first in one spin. In the latter case it differentiates that factor by the mean field of the fresh spin, since the initial state factorizes. For the repeated bond the exact partial swap has Bloch vector
$$
 S_i\cos^2(Jt)+S_j\sin^2(Jt)+(S_j\times S_i)\sin(Jt)\cos(Jt).
$$
The pair mean field rotates about the conserved $S_i+S_j$ and gives coefficient $J^2(1+S_i\cdot S_j)(S_j-S_i)/2$. Subtraction gives (6).

Take the positive ring. Opposite-ring terms have $S_j^z-S_i^z=-2u<0$ and $S_i\cdot S_j<1$, while same-ring terms have zero longitudinal difference. Moreover every transverse vector has the same nonzero length at preparation. Thus its projection on $S_{i,\perp}$ is maximized by $S_{i,\perp}$ itself. Some opposite-ring bonds with nonzero weight have a different phase, already among nearby lattice points shifted along the third axis. Consequently $D_i^{(2),z}<0$ and $S_{i,\perp}\cdot D_{i,\perp}^{(2)}<0$. For the negative ring the longitudinal sign reverses. The shared first derivative gives precisely $D_i^{(2),z}/2$ for the occupation difference and $S_{i,\perp}\cdot D_{i,\perp}^{(2)}/2$ for the difference of squared coherence moduli. The strict terms persist in the infinite lattice at fixed $a$. They are of order $\epsilon$ in the dense comparison, by summing over an open set of offsets with strictly positive kernel and strict sign, and by the maximum edge and row bounds.

Both limiting errors are therefore nontrivial analytic functions. Their zero sets on any compact interval are finite. This proves the volume assertions, including for intervals disjoint from the perturbative regime. It gives no lower bound at an arbitrary prescribed isolated time. A nonzero squared-modulus difference also forces a complex coherence difference by the triangle inequality.

## 5. Resolution

There is no dynamical spatial mesh in the argument. The exact streaming positions and the periodized Fourier kernel specify every bond. For instance on a grid of spacing $h=L/N_h$ with $2\pi/h>8$ in every coordinate, trigonometric interpolation of the kernel is exact, as all its frequencies lie in $[-4,4]^3$. Refining this auxiliary grid leaves every coupling unchanged. For approximate positions or time sampling, a uniform displacement $O(h)$ or piecewise freezing over a step $\Delta$ changes absolute incident sums of coupling errors by $O(h+\Delta)$, by the same summable derivative bounds. Duhamel with (5) gives $O_{H_0}(h+\Delta)$ error for a local observable, and the analogous mean-field estimate follows by Gronwall. Resolving the separate small-$\epsilon$ response by such approximations requires errors $o(\epsilon)$ or exact treatment. Subdividing a spin into new independent spins would change the model.
