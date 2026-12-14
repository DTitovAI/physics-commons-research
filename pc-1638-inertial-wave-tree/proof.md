# A sustained upscale current carried by 3D waves of one helicity

**Scope.** This is a partial answer to [PC‑1638](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1638). We give an existence mechanism under deliberately chosen forcing, damping, geometry and phases. We can prescribe any finite duration and any finite band ratio before choosing the experiment. A stationary variant has a small additional force. Neither construction is an onset theory for generic stationary turbulence at fixed Rossby number.

## 1. Main finite-time statement

On a periodic box use normalized volume and
$$
 \partial_t v+v\cdot\nabla v+F e_3\times v+\nabla p
     =\nu\Delta v-D(|\nabla|)v+G,\qquad \nabla\cdot v=0.             \tag{8}
$$
Here $F=2\Omega>0$, and $D$ is a nonnegative scalar Fourier multiplier on wavenumber modulus. For a Fourier set $S$ symmetric under negation let
$$
   I_S(v)=\sum_{k\in S}
       \operatorname{Re}(\overline{\hat v_k}\cdot
                   \widehat{-\mathbb P(v\cdot\nabla v)}_k).
$$
Positive means a gain. Use the horizontal or total ball of radius $R$ for $S_R$. Define $I_S^+$ by replacing all three fields in this cubic by the positive-helicity projection restricted to $k_3\ne0$. In the full equation it is the contribution involving only these three-dimensional homochiral legs.

For every $T<\infty$ and sufficiently small $\eta>0$, there exist arbitrarily large periodic cubes, arbitrarily small $\nu>0$, arbitrarily large $F$, a smooth drag supported in $|k|<2\eta$ or $|k|>1/(2\eta)$ and a single real pair of forced wavevectors of modulus one, for which there is a smooth solution on $[0,T]$ satisfying simultaneously for every $3\eta\le R\le1/2$
$$
 \begin{aligned}
   |I_{S_R}(v)-1|&<3\eta,\qquad
            |I_{S_R}(v)-I^+_{S_R}(v)|<\eta,\\
   |\langle v,G\rangle-1|&<\eta,\qquad
   \sum_{k:\ |k|<2\eta}D(|k|)|\hat v_k|^2>1-3\eta .                 \tag{9}
 \end{aligned}
$$
The solution can be made arbitrarily close in the absolute sum of velocity coefficients, including one physical derivative, to a field with only these positive-helicity vertically varying modes. The projected equation retaining **only** those modes also admits the same construction and estimates. Thus the mechanism does not require a vertically invariant mediator. While each carrier is three-dimensional in the wavevector sense, the increasingly slow modes can have very small nonzero vertical wavenumber. This does not show scale-independent separation from the slow plane.

The forcing in (9) is an inertial wave of fixed coefficient modulus $1/2$ and a conjugate, and the root wave has coefficient modulus near one. Both the horizontal and vertical periods can be made arbitrarily long in forcing units. The limit sends the Rossby number to zero and allows the height to grow as needed. We do not hold rotation fixed while taking height to infinity.

## 2. Ideal resonant dynamics and the periodic approximation

Use [geometry](geometry.md) and [the tree estimates](tree.md). Choose the unit root with rational components and $0<\mu\le1/20$ by rational parametrization of the unit circle. First choose the finite depth $d$ so that the unfinished power and the stability and flux errors of (5)–(7) are each below $\eta/10$ on the prescribed interval, decreasing the errors further if necessary. Fix the entire resulting tree. The support consists of all its nodes with signed copies. Triangles of carrier wavevectors have exactly the parent relations and their signed permutations. Interactions with other outputs have a nonzero frequency mismatch unless the coefficient vanishes, by the induction in [geometry](geometry.md).

Let $l_1,\ldots,l_M$ be the terminal vectors, including all exits and unfinished tips. A node $v$ is the sum of the leaves in its subtree. Represent it by the corresponding indicator vector $n_v\in\mathbb Z^M$. These labels add **exactly** for each triangle. Define $K n=\sum l_j n_j$, and $\omega_j=w(l_j)$. Then $\omega\cdot n_v=w(K n_v)$. Negations have the opposite frequencies.

On a cube of period $2\pi L$ use $L$ a multiple of the root denominator. Round the leaves to $L^{-1}\mathbb Z^3$, preserving the root exactly by correcting the last leaf. Extend by addition to the linear map $K_L$. On every fixed finite set of labels the errors are $O_d(1/L)$. At all carrier labels and all their nonzero physical pair sums, projections and normalized frequencies change by $O_d(1/L)$ because the original finite set stays away from zero. For large $L$ no extra spatial relation of order at most three is created among the carriers. All tilts remain positive on the positive representatives. One can keep the same finite drag with plateaux as in [the reference array](tree.md). Constants hereafter may depend arbitrarily on the fixed experiment, including its detunings.

## 3. Nonresonant corrector

On the auxiliary torus $\mathbb T^M$ use the physical gradient $\nabla_L=K_L\nabla_\theta$ so the wavevector of label $n$ is $K_L n$. Use the orthogonal solenoidal projection at that vector. At all labels with zero physical wavevector put the field equal to zero. Such labels have no nonlinear source in divergence form, since this derivative acts at the output. Write $\mathcal A_L$ for the skew projected operator $-\mathbb P_L(e_3\times\cdot)$, and $\mathcal B_L$ for the projected negative advection. Solutions on this torus restrict to physical solutions by $\theta_j=l_{j,L}\cdot x$, because differentiation, solenoidal projection and multiplication then commute with evaluation. If several labels have the same physical wavevector, their Fourier coefficients add before projection with exactly the same matrix.

Let $A_v(t)$ be the reference-initialized resonant evolutions with exterior sinks only, from Section 3 of [tree](tree.md). As leading field $V$ take the positive carriers
$$
       A_v(t) h(K_L n_v)\exp(i n_v\cdot\theta+i F\omega\cdot n_v t)
$$
and their conjugates, with a consistent local choice of phases for the rounded polarizations. Apply the force only at the root with the same polarization and temporal factor. In $(\partial_t-F\mathcal A_L+D)V-\mathcal B_L(V,V)-G$, the intended resonant terms cancel up to $O((1+F)/L)$ by smooth dependence of the coefficients and the ideal frequency assignment. In particular the input beat phases of intended interactions equal their output phases before rounding and by construction also in the approximate field after rounding.

For every other nonzero contribution to $\mathcal B_L(V,V)$ decompose it in the two physical helicities at its sum label $n$. Write it $b_{n,\tau}(t)e^{in\cdot\theta+iF\omega\cdot nt}$, for helicity $\tau=\pm1$. Add to $V$ the term
$$
      \frac{b_{n,\tau}(t)e^{in\cdot\theta+iF\omega\cdot nt}}
       {i F(\omega\cdot n-\tau w(K_Ln))}.                             \tag{10}
$$
The denominator is bounded below by $c_d F$ for all large $L$ on this finite list. Intended spatial sums in the opposite helicity are included here. Repeated parallel inputs have no advection. Reality follows by pairing opposite labels. With $W$ the corrected field and $R$ its residual in (8) after projection, every fixed profile Sobolev norm satisfies
$$
   \|W-V\|_{H^a}\le C_{a,T}/F,\qquad
   \|R\|_{H^a}\le C_{a,T}\big(F^{-1}+(1+F)/L+\nu\big).              \tag{11}
$$
Indeed the fast derivative minus the skew linear part on (10) removes precisely the otherwise unbalanced interaction. Slow derivatives of its coefficients are bounded since the tree dynamics is finite, as are its drag and advection contributions after the factor $1/F$. This is a finite list estimate, with no uniform small-divisor assumption at higher orders.

## 4. Comparison with an exact solution on the whole interval

Use an integer $a>M/2+3$. The linear maps $K_L$ have uniformly bounded norm for this fixed tree. In the auxiliary variables the transport velocity is $K_L^{\mathsf T}v$, divergence free, and $\mathbb P_L$ is an orthogonal matrix multiplier commuting with all profile derivatives. For the projected equation started with $W(0)$, put $Y=\|v-W\|_{H^a}$. The derivative energy estimate yields
$$
          Y'\le C_a(1+\|W\|_{H^{a+1}}+Y)Y+\|R\|_{H^a}.               \tag{12}
$$
To see this, test each differentiated error equation against the differentiated solenoidal error. The undifferentiated transport term integrates to zero. Its commutator costs the Lipschitz norm times the Sobolev norms by the product estimate at $a>M/2+1$. When the derivative lands on $W$ one extra derivative of this finite profile suffices. The skew term vanishes and viscosity and drag have favorable sign. No constant multiplying the error grows with $F,L$ or $1/\nu$. The higher-dimensional norm avoids losing a box-volume factor at this step.

For existence, apply this estimate to symmetric profile Galerkin truncations containing the finite support of $W$. Their initial error is zero. The residual is projected contractively. Gronwall up to $Y=1$ closes the estimate by first taking $F$ large, then $L/F$ large and $\nu$ small. At fixed parameters the bounds give a limit by compactness in a weaker Sobolev norm and the equations for the coefficients. Higher differentiability follows from the higher energy estimates with the bounded Lipschitz norm of the solution, starting from the finite initial profile. Thus the lifted solution is smooth through $T$. The same estimates give uniqueness in this class. The physical restriction is a smooth solution of the original untruncated equation.

Absolute Fourier sums with one label derivative are controlled by $H^a$ by Cauchy–Schwarz. Restriction cannot increase the sum of coefficient norms and $|K_L n|\le C_d |n|$. Hence the physical solution and leading carriers have arbitrarily small difference in the absolute sum including one physical derivative, uniformly through time $T$. In particular all cubic fluxes on **arbitrary sharp subsets** differ arbitrarily little by expanding the product and using the convolution inequality. This holds for the projected positive-helicity, vertically varying part too. The bounds compare to the rounded finite carriers. They do not compare discontinuous cutoff membership before and after rounding.

## 5. Flux and helicity conclusion

Among the leading rounded carriers the only spatial triangles in the cubic flux are the original ones. Their fast time factors cancel. Their contributions are those of (4) up to $O_T(1/L)$, uniformly for subsets of the finite list. For every stated cutoff all low exits are inside and the root and all high exits outside, using $w\le1/20$ and the rounding margin. Equations (5)–(7) and the comparison therefore give (9). The drag and root power comparisons use the same finite-set estimates and (11)–(12). The unforced intermediate modes cannot supply an unaccounted source in (9).

If the entire equation is projected onto positive spatial helicity and $k_3\ne0$, insert that orthogonal projection also on the auxiliary torus. Omit the unwanted polarizations and zero-vertical outputs from (10). The transport cancellation in the energy estimate still holds because the test error belongs to the projected subspace. This proves the claimed version without any planar or opposite-helicity degrees of freedom. The unprojected version is the main result.

The order of choices matters. The solution, box and damping can depend on $\eta,T$. The estimates do not say that a single finite-box trajectory has the property as $T\to\infty$. [A stationary variant](stationary.md) records what changes when a small additional forcing budget is allowed. See also [limitations and checks](audit.md) and [sources](sources.md).
