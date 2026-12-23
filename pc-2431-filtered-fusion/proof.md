# A separated-shape measurement of a continuum fusion coefficient

This is a partial result. We extract a signed, outer-filtered, spherically averaged scalar fusion rule. The coefficient is a continuous test of the amplitude-weighted normalized shapes on sets **away from every collision**. This matters because weak convergence on such sets does not by itself license taking a collision limit. The second, [nonlinear result](velocity.md), uses the same fixed-ratio strategy but a local conservation equation in place of a closed hierarchy.

## 1. Precisely which symmetry data

Sample at a uniform point $x$ (equivalently at the same physical time on a volume-sampling incompressible tracer). Let $A_R$ be the local root mean square of $\theta(x+Ry)-\theta(x)$ over a fixed smooth probability window in the unit ball. Set $B_R=E A_R^4$ and $\Theta_R(y)=(\theta(x+Ry)-\theta(x))/A_R$. Assume positive finite $A_R$ almost surely with $0<B_R<\infty$. Write $\theta_a=\theta(x+Ra)$. Our observable is
$$
 H_R(a,b,c,d')=\frac{E[(\theta_a-\theta_b)^2(\theta_c-\theta_{d'})^2]}{B_R}.
$$
It equals the corresponding fourth moment of $\Theta_R$ under probability density $A_R^4/B_R$ relative to physical sampling. Throughout, $d'$ denotes the fourth slot and $d$ the dimension. No tracer clock change is used. Convergence of the required tests follows, for example, from convergence in law with uniform integrability of the tested products under that tilt. Ordinary convergence under the original law is insufficient. For example, two equally likely normalized shapes with different product values can be assigned amplitudes 1 and 2, or 2 and 1. Their unweighted law and $B_R$ coincide but their tilted products differ.

Use the homogeneous incompressible Kraichnan hierarchy in $d\ge2$, $0<\xi<2$, $\beta=2-\xi$, with scale and time units such that
$$
 D(y)=|y|^\xi[(d-1+\xi)I-\xi\hat y\otimes\hat y],\qquad
 M=-\sum_{i<j}D(x_i-x_j):\partial_i\partial_j.
$$
Assume the stationary inertial (zero molecular diffusivity) equation for the continuous fourth correlation $F_4$ in physical coordinates off all diagonals,
$$
 M F_4=-\sum_{i<j}\chi(x_i-x_j)C(x_k-x_l),
$$
where $k,l$ are the complementary slots, $C$ is the two-point correlation and $\chi$ the smooth even injection covariance. These equations fix the signs and the normalization of the white forcing. The result does not pass through a molecular boundary layer. Assume that $C(y)-C(0)=O(|y|^\beta)$ and that the rescaled difference $R^{-\beta}[C(Ry)-C(0)]$ is locally uniformly Hölder of order $\min(1,\beta)$, as for the isotropic pair power. Take $B_R\ge c_0 R^{2\beta}$ for small $R$ (by Jensen if $E A_R^2\gtrsim R^\beta$).

On bounded sets assume $H_R$ uniformly bounded and $H_R(a,b,c,d')=O(|a-b|^\alpha)$ for some $0<\alpha\le\min(1,\beta)$. A sufficient input is a directional fourth moment bound $E|\theta_y-\theta_0|^4\le C_* B_R |y|^{2\alpha}$ there, by Cauchy–Schwarz. This upper bound need not give the pair exponent. The useful case is $\alpha<\beta$.

Take real smooth zero-integral functions $\psi,\phi$ on disjoint compact supports away from a ball around 0. Put $T(c,d')=\psi(c)\phi(d')$. Write $\langle T,H(a,b)\rangle$ for integration over both outer slots. The signed observable
$$
 P_R(s)=-\tfrac12\mathop{\rm avg}_{|n|=1}
 \langle T,H_R(sn/2,-sn/2)\rangle
$$
is the inner squared difference times the two outer scalar averages against $\psi,\phi$, divided by $B_R$ and averaged. This follows by expanding the outer square. No factorization is assumed.

## 2. Recover the missing contact term at separated points

Define in dimensionless slots
$$
 S_R=-\frac{4R^\beta}{B_R}\sum_{i<j}
 [\chi(R x_{ij})-\chi(0)][C(Rx_{kl})-C(0)],
\quad Q_R=M H_R-S_R,\quad x_{ij}=x_i-x_j .
$$
Here $S_R=O(R^2)$ locally with the same uniform small prefactor in the order-$\alpha$ Hölder bound. The factor $R^\beta$ comes from rescaling $M$. Expansion gives $H_R=4F_4(R\,\cdot)/B_R$ modulo a sum of terms each independent of one slot. $M$ preserves that space because every term differentiating an absent argument vanishes. Subtracting the constants inside the products also changes only that space. Consequently, in distributions on separated configurations, $Q_R$ is a sum of terms each missing a slot. This conclusion uses the actual expansion, including coincident products such as $E[\theta_a^2\theta_c\theta_{d'}]$, and requires no evaluation of the four-point equation at a coincidence.

Terms missing an outer slot are annihilated by $T$. Symmetrizing in $a,b$ gives
$$
 q_R(a,b)=\langle T,Q_R(a,b)\rangle=g_R(a)+g_R(b)
$$
on the inner ball off $a=b$. Fix unit-mass smooth bumps $\mu,\nu$ in two mutually separated subballs of this ball, away from a smaller ball of possible $v$ about 0. Then
$$
 2g_R(v)=\int\mu(b)\nu(z)
 \big[q_R(v,b)+q_R(v,z)-q_R(b,z)\big]\,db\,dz.                 \tag{1}
$$
The second test point is essential. A single integration of $q_R(v,b)$ leaves an unknown constant.

Here is a precise smooth-test implementation of (1). Average the bracket over an additional common translation $t$ with a smooth compactly supported probability density $\rho(t)$. Translate the two inner arguments of each $Q_R$ by $t$ and replace $T(c,d')$ by $T(c-t,d'-t)$. This preserves the expression by simultaneous translation invariance. In the first term change variables to $a=v+t$, $b'=b+t$. The weight becomes
$$
 \rho(a-v)\mu(b'-a+v)T(c-a+v,d'-a+v).
$$
The second term uses $\nu$ instead. In the last term both $b,z$ are already integrated and the translated weight is averaged in $t$. In each case all four variables have smooth compact weights at uniformly positive pair distances. Move the generator onto these weights by distributional duality. Thus (1) defines a smooth representative on the small ball with uniform derivative bounds there, using only separated $H_R$ and the known $S_R$. In particular if $H_R$ converges weakly on separated configurations as $R\to0$, then $g_R(0)$ converges by a fixed finite set of tests, with no differentiation of limiting observations. This also identifies the smooth representative if (1) was initially only distributional.

## 3. Uniform approach to the diagonal

Write $h=a-b$, $X=(a+b)/2$, and $f(s)=-2P_R(s)$. Put
$$
 b_R=2g_R(0)+\langle T,S_R(0,0)\rangle .
$$
The angularly averaged integrated right hand side of $M H_R=S_R+Q_R$ at $X=0$ is $b_R+O(s^\alpha)$. For clarity the inner pair on the left gives
$$
 D(h):\partial_h^2-\tfrac14 D(h):\partial_X^2.
$$
Use translation invariance to replace $\partial_X$ on $H_R$ by $-\partial_c-\partial_{d'}$. Terms without $h$ derivatives, other than the radial principal part, are then $O(s^\alpha)$ after moving the outer derivatives to the weights and coefficients. These coefficients and the required outer derivatives are bounded because the outer supports are separated. This argument does not differentiate $D(h)$ in an outer variable.

The terms with just one $h$ derivative for outer slot $c$ have the form
$$
 -[D(a-c)-D(b-c)]:\partial_h\partial_c H_R
$$
and likewise for $d'$. The divergence of the bracket in $h$ is zero by incompressibility. Integrating by parts in the outer variable therefore makes the mixed terms $\operatorname{div}_h J$ with $|J|\le C s^{1+\alpha}$, since the coefficient difference and its outer derivatives are $O(s)$. The principal part is in divergence form as well. Its angular mean is $(d-1)s^{1-d}(s^{d-1+\xi} f')'$. In particular with $j(s)$ the mean radial component of $J$,
$$
 [(d-1)s^{d-1+\xi} f'(s)+s^{d-1}j(s)]'
   =s^{d-1}(b_R+O(s^\alpha)).
$$
All identities can first be tested against smooth annular functions. Integration fixes the lower flux constant at zero, since a nonzero constant produces the unbounded branch $s^{2-d-\xi}$ and $s^{d-1}j$ tends to zero. Now $f(0)=0$ and the second integration gives
$$
 \boxed{ P_R(s)=-\frac{b_R}{2d(d-1)\beta}\,s^\beta
              +O(s^{\beta+\alpha}). }                              \tag{2}
$$
Every error constant is uniform in small $R$. The exponent $\beta$ is the forced pair exponent, while the outer-coefficient measurement uses the fourth-order homogeneous equation **modulo missing slots** in the small-$R$ limit. It is not claimed that the cumulative increment $H_R$ itself is a homogeneous zero mode.

If separated tilted moments converge, write $b_*=2\lim g_R(0)$. For $b_*\ne0$ the original filtered observable has asymptotic coefficient $-b_*/[2d(d-1)\beta]$ times $B_R(r/R)^\beta$, $r=sR$, along every such joint limit. If $B_R\sim C R^{\zeta_4}$ this gives $C r^\beta R^{\zeta_4-\beta}$ times that coefficient. If $b_R=0$ at a given $R$ the remainder bound alone applies. If only $b_*=0$, one has little-oh of the nominal leading term in the joint limit with no implied extra power of $R$. No general nonvanishing, pointwise anisotropic rule or convergence of the tilted law has been assumed as a conclusion.
