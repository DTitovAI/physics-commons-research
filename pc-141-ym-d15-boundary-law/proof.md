# A uniform boundary law for the number of resolvable stress tests

Denis Titov · Independent researcher · [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) · Partial result

## 1. The estimate

How many independent tests that vanish for the free Maxwell stress can respond above a prescribed threshold, when their distance from the reflection plane shrinks too?

Write $Rx=(-t,\mathbf x)$ in four Euclidean dimensions. For $0<h\le1/4$ take
$$
               \Omega_h=(h,1)\times(0,1)^3 .
$$
For smooth compactly supported complex vector fields in this box, let
$$
 (Kv)_{ij}=\tfrac12(\partial_i v_j+\partial_j v_i)
                    -\tfrac14 \delta_{ij}\operatorname{div}v,\qquad
 D(Kv)=\operatorname{div}v .
$$
Use the closure $\mathcal H_h$ of these tensor tests in $L^2$ with the full Frobenius norm. Extension by zero and integration by parts give
$$
 \|Kv\|^2=\tfrac12\|\nabla v\|^2+\tfrac14\|\operatorname{div}v\|^2
          \ge\tfrac34\|\operatorname{div}v\|^2
$$
since the Fourier multiplier of divergence has norm $|\xi|$. Thus $D$ is well defined and has norm at most $2/\sqrt3$, uniformly in $h$. Define a form by
$$
 Q_h(f,g)=\frac1{16}\iint_{\Omega_h^2}
       \overline{Df(x)}\,|Rx-y|^{-8} Dg(y)\,dx\,dy .
$$
It is compact for each $h>0$ by the bounded scalar kernel. It is positive by the cone formula in §3. For a compact Hermitian form $A$ let $N_A(\epsilon)$ count eigenvalues strictly above $\epsilon$ with multiplicities, equivalently the maximal dimension on which every nonzero vector has Rayleigh quotient strictly above $\epsilon$.

**Theorem 1 (kernel, no field assumption).** There are constants $c,C,\epsilon_0>0$ independent of $h$ such that, for all $0<\epsilon\le\epsilon_0$,
$$
 c h^{-3}\log^4(1/\epsilon)
 \le N_{h^4 Q_h}(\epsilon)
 \le C h^{-3}\log^4(1/\epsilon).                                  \tag{1}
$$
Also $\|Q_h\|\asymp h^{-4}$. The lower estimate holds on spans of smooth tests with disjoint supports inside the single layer $h<t<2h$. It controls arbitrary superpositions on those spans.

**Theorem 2 (one hierarchy, conditional).** Consider one translation- and rotation-invariant phase with a symmetric conserved stress on separated supports. Write $\theta$ for its trace. Let $C(s)$ denote the real radial connected correlation of two traces at physical separation $s>0$. Assume local measurability and the following **fixed annulus** input for some $a>0$, some positive $u(s)\to0$, and all sufficiently small $s$,
$$
 \sup_{1\le z\le2}
 \left|\frac{(sz)^8 C(sz)}{a u(s)^4}-1\right|\le A u(s).             \tag{2}
$$
No differentiability or given running equation for $u$ is required. The input concerns the same scalar correlation at all radii. For example a uniform separated expansion on a fixed range of time-axis distances $[1,2]$ with this rate suffices by the stated invariances.

Let $B_{r,h}$ be the reflected connected stress form on $\mathcal H_h$ at positions $rRx,ry$ with scaling factor $r^8$, reflecting both indices of the first test and conjugating that test. Use the Hermitian part. For sufficiently small $r>0$, uniformly over $0<h\le1/4$,
$$
 F_{r,h}=\frac{h^4 B_{r,h}}{a u(rh)^4},\qquad
 \|F_{r,h}-h^4 Q_h\|\le C_* u(rh).                                 \tag{3}
$$
Consequently for $2C_*u(rh)\le\epsilon\le\epsilon_0/2$,
$$
 N_{B_{r,h}}\left(a u(rh)^4 h^{-4}\epsilon\right)
               \asymp h^{-3}\log^4(1/\epsilon).                     \tag{4}
$$
For instance choosing $\epsilon=u(rh)^\gamma$, fixed $0<\gamma<1$, gives order $h^{-3}\log^4(1/u(rh))$ at a relative form error $O(u(rh)^{1-\gamma})$ on the test space constructed below with twice that threshold. There is no further relation between the rates $h\downarrow0$ and $r\downarrow0$. The distances are always positive at each stage. There is no value assigned on the reflection plane.

The stress reduction is the one in [#6837](https://github.com/OpenRSI-Foundation/physics-commons/issues/6837) and [#9036](https://github.com/OpenRSI-Foundation/physics-commons/issues/9036). In physical coordinates the reflected traceless gradient is the traceless gradient of the reflected vector, up to the common rescaling of derivatives. Integrate the symmetric-gradient part by parts against the conserved stress in each slot. Both such contributions vanish since supports are separated and compact. Each remaining trace term has factor $-1/4$, so the scalar kernel between the two $D$ maps is $r^8 C(r|Rx-y|)/16$. For the conserved traceless free Maxwell stress this entire form is zero. We assume the indicated stress identification and (2) for the interacting signal. Neither is proved here on a Wilson hierarchy.

## 2. The upper bound without a loss in the logarithm

Let $d(x,y)=|Rx-y|$. Both row and column integrals of $d^{-8}$ are bounded by $C h^{-4}$, by integration outside the radius $2h$ in four dimensions. This gives the norm upper bound by Schur's test. To control the rank, partition the time direction into layers $s\le t<2s$, $s=2^j h<1$, clipped at 1. Cover each layer by disjoint rectangular cells of side at most $s/32$ in each coordinate, up to null boundaries. A regular subdivision uses at most $C s^{-3}$ cells, hence at most $C h^{-3}$ in total by summing the geometric series.

In one such cell choose a center $x_0$. Put $d_0=|Rx_0-y|\ge s$, $z=(d(x,y)^2-d_0^2)/d_0^2$. Since $|x-x_0|\le s/16$ we have $|z|\le2/16+1/256<1/4$. Approximate $d^{-8}$ by
$$
            d_0^{-8}\sum_{j=0}^m(-1)^j\binom{j+3}{3} z^j.
$$
The tail is at most $C 2^{-m}d^{-8}$ by the convergent binomial series and comparability of $d,d_0$. For output in the cell this has range in polynomials of four variables of degree at most $2m$, restricted to the cell. Thus the whole approximant has rank at most $C h^{-3}(m+1)^4$. The same pointwise tail bound holds on the whole domain with one constant. By the row and column estimates, composing with $D^*,D$ and multiplying by $h^4/16$ gives operator error at most $C2^{-m}$. Symmetrization costs at most a factor two in rank. Choosing $m=O(\log(1/\epsilon))$ proves the upper bound. In particular we have paid no extra factor for the number of layers.

## 3. A lower bound over the entire spatial layer

We use the grid argument of [#9036, §§3–4](https://github.com/DTitovAI/physics-commons-research/blob/6c6c223f06be7c812a01b6ea1745e233f1be72e5/pc-141-ym-d15-resolution/proof.md) with **different numbers of cells in time and space**. A direct sum of unrelated lower bounds on disjoint boxes would leave cross terms uncontrolled. Here spatial Fourier integration cancels the cross terms across the whole layer.

The identity, with no Fourier prefactor in the integral, is
$$
 (t^2+|\mathbf z|^2)^{-4}
 =\frac1{1536\pi}\int_{E>|\mathbf p|}
 e^{-tE+i\mathbf p\cdot\mathbf z}(E^2-|\mathbf p|^2)^2\,d^3\mathbf p\,dE,
 \quad t>0 .                                                       \tag{5}
$$
For a real spatial tilt of norm smaller than $t$, a Lorentz boost preserves the cone, the measure and the quadratic form and reduces the time parameter to the square root of $t^2$ minus the squared tilt. Radial integration at fixed $E$ gives $32\pi E^7/105$, then Laplace integration gives the normalization. Continue the tilt along the complex line in the direction of $\mathbf z$ using absolute convergence in the strip. Thus the form is an integral of squared Laplace–Fourier transforms of $Df$ with a positive weight.

Take $n\ge1$ and $\eta=h/n$. Use $n$ time cells starting at $h$, and $m=\lfloor1/\eta\rfloor$ spatial cells per axis starting at zero, all of side $\eta$. Let $b_j=b_0+\eta j$ be their centers. Choose one fixed smooth nonzero nonnegative bump $\phi$ supported in the ball of radius $1/16$ around zero with $\|K(e_0\phi)\|=1$, where $e_0$ is the time unit vector. Put $v_j=e_0\eta^{-1}\phi((x-b_j)/\eta)$. The $Kv_j$ are orthonormal by scaling and disjoint supports. For $f=\sum c_j Kv_j$ the transform of $Df$ is
$$
 E\eta^3\widehat\phi(\eta E,\eta\mathbf p)
 e^{-E b_{0,t}+i\mathbf p\cdot\mathbf b_0}
       \sum_j c_j e^{-\eta E j_0+i\eta\mathbf p\cdot\mathbf j}.
$$
In (5) restrict $q=\eta E$ to $[6,7]$ and $\xi=\eta\mathbf p$ to $[-\pi,\pi]^3$. This is inside the cone with uniform margin $36-3\pi^2>0$ in squared units. The real part of the transformed bump is at least $e^{-7/16}\cos(\sqrt3\pi/16)\int\phi>0$. The center contributes a squared factor at least $e^{-14(n+1/2)}$. The squared derivative factor gives order $\eta^4$, the cone weight order $\eta^{-4}$, and the integration volume factor $\eta^{-4}$. Integration over $\xi$ kills every cross term between different spatial indices **regardless of $m$**. Hence
$$
 Q_h(f,f)\ge c\,\eta^{-4}e^{-C n}
     \sum_{\mathbf j}\int_6^7\left|\sum_{l=0}^{n-1}c_{l,\mathbf j}e^{-ql}\right|^2dq .
$$

For completeness set $\alpha=1/1024$, $I=[\alpha,2\alpha]\subset[e^{-7},e^{-6}]$. For $p(z)=\sum_{l<n}c_l z^l$,
$$
 \int_I |p|^2\,dz\ \ge\
 \frac{\alpha}{n^2\,4104^{2(n-1)}}\sum_{l<n}|c_l|^2.
$$
Indeed the shifted Legendre polynomial $P_j(2(z-\alpha)/\alpha-1)$ has squared integral $\alpha/(2j+1)$ and coefficient one-norm at most $4104^j$. For the latter expand it as $\sum_{i=0}^j(-1)^{j-i}\binom ji\binom{j+i}i(z/\alpha-1)^i$ using Rodrigues' formula and bound $\binom{j+i}i\le4^j$. Cauchy–Schwarz in the normalized basis gives the displayed inequality. Substitution $z=e^{-q}$ includes $I$ with weight $dz/z\ge dz$. It follows that
$$
                h^4 Q_h(f,f)\ge c_1e^{-C_1 n}\|f\|^2               \tag{6}
$$
on the entire span of dimension $n\lfloor n/h\rfloor^3\ge c h^{-3}n^4$. The constants are independent of $h$. Take $n=\lfloor\log(1/\epsilon)/(2C_1)\rfloor$ for sufficiently small $\epsilon$. This proves (1). Taking $n=1$ proves the norm lower bound.

## 4. Transporting the coefficient from one fixed annulus

The change of scale in (3) is important. A bound with a constant depending on the shape of each box would allow an uncontrolled loss as $h\to0$.

Set $A_0(s)=s^8 C(s)/a$ and $s_0=rh$. By (2) at $z=2$ and at the next radius with $z=1$,
$$
 u(2s)^4(1+O(u(2s)))=u(s)^4(1+O(u(s))).
$$
First obtain comparability by using the smallness of both errors, then obtain $|u(2s)^4-u(s)^4|\le C u(s)^5$. In particular $u(2s)/u(s)\to1$. Decrease the allowed upper bound on $r$ so that the ratio is at most $2^{1/4}$ at every scale needed up to $6r$. This uses just the limit at zero.

For $s_0 2^j\le w\le 2^{j+1}s_0$ and $w\le 3r$, telescope the fourth powers and use (2) at the last step to obtain
$$
 \left|\frac{A_0(w)}{u(s_0)^4}-1\right|
 \le\frac{C}{u(s_0)^4}\sum_{i=0}^j u(2^i s_0)^5
 \le C' u(s_0) 2^{5j/4}.                                         \tag{7}
$$
Uniformity does not require that the right hand side stay small for large $j$. On $2^j h\le d(x,y)<2^{j+1}h$ the absolute error kernel in (3), before the bounded $D$ maps and the factor $1/16$, is at most $C h^4 d^{-8}u(s_0)2^{5j/4}$. Each row or column sees at most $C(2^j h)^4$ volume there. Since $2h\le d<3$, the row and column errors summed over the whole box are at most
$$
                  C u(s_0)\sum_{j\ge0}2^{-11j/4}.
$$
This proves (3) by Schur's test. The count in (4) follows by comparing (1) at $\epsilon\pm C_*u(s_0)$ by the variational principle. Enlarge $C_*$ to be positive. Equations (6) and (3) also give the relative-error statement. This argument permits arbitrarily rapid shrinking of $h$.

**Finite calibration at the nearest scale.** Alternatively replace $a u(s_0)^4$ in (3) by $(2s_0)^8 C(2s_0)$. Its relative discrepancy is $O(u(s_0))$ by (2). The normalized kernel has uniformly bounded norm by §2, so the result holds with changed constants. This removes the coefficient from the normalization once the annulus estimate is available. It does not verify that estimate from one reading.

## 5. Two controls on the interpretation

**A sharp error example for the scalar input.** For $s>0$ consider
$$
 C(s)=\frac16\int_0^1 t^3 s^{-8+t}\,dt,\qquad a=1,\quad
 u(s)=1/\log(1/s)\quad (s\text{ small}).
$$
This is a reflection-positive scalar kernel on separated tests. For each power use (5) with weight proportional to $(E^2-|\mathbf p|^2)^{2-t/2}$ on the same cone. The same real-tilt argument and homogeneity give the formula with a finite positive normalization for all $0\le t\le1$. Integrating positive forms preserves positivity. This example does not assert a conserved interacting stress with this trace.

Write $L=\log(1/s)$. Extending the scalar integral for $s^8 C(s)$ to $t=\infty$ gives $L^{-4}$, with tail $O(e^{-L}/L)$ for $L\ge1$. Uniformly for $z$ in any fixed compact subinterval of $(0,\infty)$,
$$
       (sz)^8 C(sz)/u(s)^4=1+4u(s)\log z+O(u(s)^2).                 \tag{8}
$$
In particular (2) holds. On normalized test vectors supported in a ball of radius $h/8$ about $(3h/2,1/2,1/2,1/2)$ set $x=(0,1/2,1/2,1/2)+hX$, and similarly for $y$. Use $v=h^{-1}e_0\phi(X)$ with $\phi$ a fixed translated nonnegative bump normalized as in §3. Then $D(Kv)=h^{-2}\partial_0\phi(X)$, and all powers of $h$ cancel in the normalized form. By (8) the difference divided by $u(rh)$ tends on this test to the form with scalar kernel $4|RX-Y|^{-8}\log|RX-Y|$ between the two divergences, including the factor $1/16$. This limit can be made nonzero. Integrate both derivatives by parts. At the common center the mixed time derivative of $s^{-8}\log s$ is $3^{-10}(72\log 3-17)>0$. Choose the bump support small enough for positivity throughout by continuity. Consequently the $O(u(rh))$ operator error in (3) is sharp for the class of scalar inputs with (2) under this normalization. The example imposes no conventional Yang–Mills running law.

**A fixed reference radius can lose the signal.** In the same example take $h=\exp[-\log^2(1/r)]$. Then $u(rh)/u(r)\to0$. Replacing $u(rh)$ by $u(r)$ in the definition of $F_{r,h}$ multiplies a uniformly bounded operator by a factor tending to zero. Meanwhile $h^4 Q_h$ has norm bounded away from zero. Thus the box-scale normalization from a fixed-shape estimate cannot just be carried over unchanged.

## 6. Scope and relation to previous work

[The earlier fixed-space estimate](https://github.com/DTitovAI/physics-commons-research/blob/268b7ab46615cc05cd6df8f8c7a9cb7118e28f80/pc-141-ym-d15-stress-packets/5-stability.md) concerns finitely many chosen probes. [#9036](https://github.com/OpenRSI-Foundation/physics-commons/issues/9036) proves the fourth power of the logarithm for any one fixed separated box. Its constants can depend on the distance to the reflection plane. Here the matching bounds are uniform in that distance after scaling, and the number grows as the inverse **third** power of the distance times the fourth power of the logarithm. We use the same cone identity and polynomial estimate. The changes are the whole-layer rectangular grid, the layerwise approximation in operator norm and the dyadic control from a single annulus. The scalar lower example separates the reference scales.

The comparison with other interaction tests, including [#6714](https://github.com/OpenRSI-Foundation/physics-commons/issues/6714) and [#7320](https://github.com/OpenRSI-Foundation/physics-commons/issues/7320), is one of scope. The present question concerns the number of simultaneous stress probes as both parameters change. It does not establish the conventional hierarchy or its nonlinear identities. The assumptions of (2) must hold on one identified phase with the stated Ward conservation. No limit at coincident insertions, field identification on the actual Wilson trajectory, or mass gap is claimed. YM-D15 and PC-141 remain open.
