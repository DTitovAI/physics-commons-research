# How much of the return to a stretched filament can come from planar stresses?

## 1. Observable and result

In the two-dimensional description of Morozov, Lellep, Capocci and Linkmann [§II B and Fig. 6](https://arxiv.org/abs/2509.03175), wall-normal extension builds $C_{yy}$. Shear produces $C_{xy}$ and $C_{xx}$. Competing stress gradients then drive the secondary flow. The proposal is already nonlocal. In a turbulent channel we need the part of this return that sustains **spanwise contrast**. A large total stretch, or a vortical flow passing through the observation region, need not supply that part.

Here is a conditional test. Choose a moving core, a direction $i=y$ at its upstream end or $i=x$ at its downstream end, and a time interval. We derive three results.

* An exact scalar budget gives the work required of the spanwise-dependent extension in that core. Transport, pressure-independent mean stretching, rotation/shear terms, nonlinear relaxation, diffusion and change of storage are accounted for separately.
* In the Stokes response the core's own excess normal stress opposes precisely that work, in any channel aspect ratio. The required return must come from elsewhere if the work is positive. A signed identity gives the required projection of every other stress.
* There is an explicit error bar for using a two-dimensional Stokes solve at each spanwise location. It is second order in spanwise wavenumber for the in-plane stress block. The mixed spanwise stresses enter already at first order. A pressure gradient invisible to the planar solves can even reverse the sign in three dimensions.

The test concerns a specified part of the cycle. We do not attribute the observed turbulent structures to a particular source without measured correlations.

## 2. An exact local budget

Use a periodic channel in $x,z$ with walls $y=\pm1$, velocity $v=0$ there and smooth positive definite conformation $C$. Put $G_{ij}=\partial_j v_i$, $\mathcal D=\partial_t+v\cdot\nabla$. In the convention of [the model paper, (1)–(3)](https://arxiv.org/abs/2509.03175), after multiplying momentum and its pressure by $R=\mathrm{Re}$, the equations are
$$
 \mathcal D C=GC+CG^T+\kappa\Delta C-\lambda(C)(C-I),\qquad
 \lambda(C)=\frac{1+\epsilon(\operatorname{tr}C-3)}{\mathrm{Wi}},
$$
$$
 R\mathcal D v=-\nabla p+\beta\Delta v+\alpha\nabla\cdot C+2e_x,
 \qquad \nabla\cdot v=0,\qquad
 \alpha=(1-\beta)/\mathrm{Wi}.
 \tag{1}
$$
Here $0<\beta<1$, $\mathrm{Wi}>0$, $\kappa\ge0$, $0\le\epsilon<1/3$ and the rescaled pressure is periodic. The Stokes case means the reduced equation at $R=0$. We keep the paper's wall prescription for conformation (evolution there with diffusivity set to zero). We impose no vanishing normal derivative.

An overbar averages over the whole $z$ period, $Q=I-\overline{\phantom{C}\cdot\phantom{C}}$, $U=\bar v$, $q=Qv$. Use ordinary volume integration throughout. Choose a smooth nonnegative weight $\chi$ supported away from the walls, for instance a smooth $x,y,t$ window times a positive, possibly sharply concentrated $z$ window depending also on $x,y,t$. Require the conditional mean below to extend smoothly where the first window vanishes, as it does in that example. For a fixed $i\in\{x,y\}$ define
$$
 c=C_{ii},\quad \langle f\rangle_\chi=\overline{\chi f}/\bar\chi,\quad
 b=\exp\langle\log c\rangle_\chi,\quad L=\log(c/b),\quad
 j=\tfrac12(c-b-bL),\quad J(t)=\int\chi j .
$$
The mean $b$ is independent of $z$. The scalar $j$ is nonnegative. We have $\overline{\chi L}=0$ and $2\overline{\chi j}=\overline{\chi(c-b)}$. Thus storage measures the weighted arithmetic minus geometric mean, and vanishes for a spanwise-constant diagonal. For a single unweighted $z$ period, uniform amplification of every $c$ multiplies this storage by the same factor.

Define the desired work and its template
$$
 T=Q\{\chi(c-b)e_i\otimes e_i\},\qquad
 W=(T,\nabla q)=\int\chi(c-b)\partial_i q_i ,
 \tag{2}
$$
where tensor pairings are volume Frobenius integrals. At every $R$ the instantaneous balance is
$$
 J'=W+B_{\rm mean}+B_{\rm shear}+B_{\rm move}-D_\kappa-D_\lambda ,
 \tag{3}
$$
$$
 \begin{aligned}
 B_{\rm mean}&=2\int\chi j\,\partial_i U_i,\\
 B_{\rm shear}&=\sum_{l\ne i}\int\chi(1-b/c) C_{il}\partial_l v_i,\\
 B_{\rm move}&=\int j(\mathcal D\chi+\kappa\Delta\chi)
                 -\tfrac12\int\chi L\, q\cdot\nabla b,\\
 D_\kappa&=\tfrac{\kappa}{2}\int\chi b|\nabla L|^2,\qquad
 D_\lambda=\tfrac12\int\chi\lambda(C)(c-b)(1-1/c).
 \end{aligned}
$$
No sum over $i$. In particular a fitted drift of the core does not by itself remove inflow. Changes of the mask, transport relative to the mask and variations of the reference are all included.

To prove (3), apply $\mathcal D-\kappa\Delta$ to $j$. Its first derivatives in $c,b$ are $(1-b/c)/2,-L/2$, and the Hessian on the spatial gradients gives $b|\nabla L|^2/2$. On integrating, the $z$-independent terms of $(\mathcal D-\kappa\Delta)b$ disappear, leaving $q\cdot\nabla b$. No-slip, incompressibility and compact interior support permit the integrations by parts. Use (1) and split the diagonal stretching into the two terms in (2) and $B_{\rm mean}$. If a window reaches the walls, add $\kappa\int_{\partial\Omega}(\chi\partial_n j-j\partial_n\chi)$ to $B_{\rm move}$.

Only $D_\kappa$ is automatically a loss among the two displayed $D$ terms. Write $\Lambda=\langle\lambda(C)\rangle_\chi$. The part of $D_\lambda$ with $\Lambda$ substituted for $\lambda$ equals
$$
 \int \chi\Lambda j+\tfrac12\int\chi\Lambda(b/c-1)\ \ge\ \int\chi\Lambda j
$$
by Jensen on $e^{-L}$. The correction is half the integral with weight $\chi$ of the conditional covariance of $\lambda(C)$ and $c-b+b/c-1$. Keep this signed correction. A high Weissenberg number alone does not control it.

For an interval $[t_0,t_1]$ the required integrated return is therefore
$$
 \mathcal W=J(t_1)-J(t_0)+\int_{t_0}^{t_1}
 (D_\kappa+D_\lambda-B_{\rm mean}-B_{\rm shear}-B_{\rm move})\,dt .
 \tag{4}
$$
If $\mathcal W\le0$ this budget alone does not require net positive extension from $q$. If $\mathcal W>0$ its source must be identified. This distinction also matters during the passage of a pre-existing filament.

## 3. The source of the extension

Use the no-slip periodic divergence-free $H^1$ space with zero spanwise mean. Define the Riesz representative $H_F$ by
$$
 (\nabla H_F,\nabla v_*)=(F,\nabla v_*)\quad\text{for every test }v_* .
$$
Existence and uniqueness follow by the wall Poincaré inequality. This operator automatically discards isotropic pressure contributions. With $F=QC$ and $\mathcal A=Q\mathcal D v$, equation (1) gives
$$
 \beta W=-\alpha(\nabla H_T,\nabla H_F)-R(H_T,\mathcal A)
 =-\alpha\|\nabla H_T\|^2-\alpha(\nabla H_T,\nabla H_{F-T})-R(H_T,\mathcal A).
 \tag{5}
$$
Indeed, test momentum with $H_T$, integrate the viscous and stress divergences once, and use (2). The constant pressure drive drops out. The part driven by $T$ itself is nonpositive. This concerns the template-weighted integral, not the sign of the strain at every point. The response to a combination of templates is the negative of a Gram matrix times $\alpha/\beta$.

Let $\|\cdot\|_{I}$ denote space-time $L^2$ on the interval and $A_*=\|\nabla H_T\|_I$. For $\mathcal W>0$, $A_*>0$ by (2), and
$$
 \|\nabla H_{F-T}\|_I\ge
 A_*+\frac{\beta\mathcal W}{\alpha A_*}
 -\frac{R}{\alpha}\|\mathcal A\|_{L^2_t H^{-1}_{\rm sol}} .
 \tag{6}
$$
Here the dual norm uses $\|\nabla v_*\|$ on the test space. This follows directly by Cauchy–Schwarz in (5). In particular the independently returning field in the Stokes balance has to exceed a specified size **and** have the opposite correlation. The chosen template has an amplitude fixed by $\chi$. For a physical division into a local excess and the rest one can normalize $0\le\chi\le1$. The remainder includes the part of the reference moved by a $z$-dependent window. This division is not a division into two realizable positive definite conformations.

## 4. A quantitative test of a stack of planar cycles

Use spanwise Fourier modes $k=2\pi n/L_z$, $n\ne0$, orthonormal in $dz$, so all modal pairings below sum by Parseval. Take real parts of Hermitian pairings, use $\nabla_k=(\partial_x,\partial_y,ik)$, $h=(x,y)$ for the planar coordinates and $\ell_k=(\pi^2/4+k^2)^{1/2}$. Thus $\|v_*\|\le\ell_k^{-1}\|\nabla_k v_*\|$. Modal norms are on the planar channel.

For any planar tensor $B$ at mode $k$, define $h_B,p_B$ by the **two-dimensional** equations
$$
 (\nabla_h h_B,\nabla_h \phi)-(p_B,\nabla_h\cdot\phi)
   =(B,\nabla_h\phi),\qquad \nabla_h\cdot h_B=0,
 \tag{7}
$$
for all planar no-slip tests, with zero mean pressure and the same velocity boundary conditions. Use the ordinary weak Stokes pressure on the periodic strip (equivalently the Lagrange multiplier for zero divergence). Embed $h_B$ with third component zero and $B$ with other entries zero. Write $H_{B,k}$ for the true modal representative, $e_B=H_{B,k}-h_B$ and
$$
 \eta_B=\frac{|k|\|p_B\|+k^2\|h_B\|}{\ell_k}.
$$
Then
$$
 \|\nabla_k e_B\|\le \eta_B .
 \tag{8}
$$
Indeed the planar lift is already three-dimensionally solenoidal. Subtract its form from the modal form against a solenoidal $v_*$. The residual is $-(p_B,\nabla_h\cdot v_{*h})-k^2(h_B,v_{*h})$. Use $\nabla_h\cdot v_{*h}=-ik v_{*z}$, Poincaré and $v_*=e_B$. In particular the pressure must be retained even if the planar velocity vanishes.

For two planar inputs $A,B$, the two residual equations combine to give
$$
 (\nabla_k H_{A,k},\nabla_k H_{B,k})
 =(\nabla_h h_A,\nabla_h h_B)-k^2(h_A,h_B)
     +(\nabla_k e_A,\nabla_k e_B).
 \tag{9}
$$
To check, test the residual for $A$ on $h_B$, obtaining $-k^2(h_A,h_B)$, and reverse the roles in the other cross term. The lifted pairing itself adds $+k^2(h_A,h_B)$.

Set $A=T_{hh,k}$ and $B=F_{hh,k}$. The planar prediction for the integrated work is
$$
 \mathcal W_2=-\frac{\alpha}{\beta}\int_I\sum_k
             (\nabla_h h_A,\nabla_h h_B)\,dt .
$$
It includes the competing $xx,xy,yy$ stresses of the original cycle evaluated slice by slice, with the spanwise mean removed. Planar solves, measured stresses and a bound on acceleration give
$$
 \begin{split}
 |\mathcal W-\mathcal W_2|
 &\le \frac{\alpha}{\beta}\int_I\sum_k
   \big[\underbrace{k^2|(h_A,h_B)|+\eta_A\eta_B}_{\text{in-plane correction}}
       +\underbrace{M_k+Z_k}_{\text{other stresses}}\big]\,dt\\
 &\quad +\frac{R}{\beta}\int_I\sum_k
 \|\mathcal A_k\|(\|h_A\|+\eta_A/\ell_k)\,dt,\\
 M_k&=\|F_{hz,k}\|\, |k|(\|h_A\|+\eta_A/\ell_k)
          +\|F_{zh,k}\|\eta_A,\qquad
 Z_k=\|F_{zz,k}\|\, |k|\eta_A/\ell_k .
 \end{split}
 \tag{10}
$$
For the remaining stress blocks pair $F_k$ with $\nabla_k H_{A,k}$ directly. Only the error has a $z$ component. Its norm is at most $\eta_A/\ell_k$, and its in-plane gradient is bounded by $\eta_A$. This proves (10), using smooth data for summation.

At fixed planar input norms as $|k|\to0$, the planar error and the $zz$ term are quadratic, but the mixed-stress error can be linear. These statements are modal. An arbitrarily long channel can still carry short waves. For example an interval with positive (4) greater than the planar prediction plus the **in-plane and inertial** error bars requires at least the remaining deficit from stress components involving $z$. If the sum of all bars is smaller than a positive planar prediction, the sign of the extension return is certified. Neither test by itself proves stability of a three-dimensional wave.

## 5. Sign reversal and sharpness of the two orders

Use spanwise averages instead of integrals in this paragraph so a real sine or cosine has mean square $1/2$ independent of the period. These are smooth instantaneous Stokes tests, not solutions of the constitutive evolution.

**Hidden pressure.** Choose a nonzero smooth $\phi(y)$ supported in the interior, and a $z$-independent mask equal to one on its support. Put
$$
 C=C_0 I+\phi(y)\cos(kz)(e_y e_y^T+\rho e_z e_z^T).
$$
Take $C_0$ sufficiently large for positivity. For $i=y$, $T=\phi\cos(kz)e_y e_y^T$. The planar velocity is zero, since the force is a planar gradient. But in three dimensions $H_{F}=(1-\rho)H_T$ since the missing $xx$ entry of a matching isotropic tensor has zero divergence. Also $H_T\ne0$: the curl of the $yy$ forcing is nonzero for $k\ne0$. Thus $\rho=0$ and $\rho=2$ give opposite signs at identical in-plane stress. The sign that supports extension can come entirely from a spanwise normal stress overcoming the direct loss.

The order $k^2$ for $\|\nabla H_T\|^2$ here is attained as $k\to0$. The upper bound follows from (8) with $h_A=0$. For the lower bound use the solenoidal test $(0,k\psi(y)\cos(kz),-\psi'(y)\sin(kz))$ with $\psi=\phi'$. It has bounded gradient as $k\to0$ and its pairing is $k\int\phi\psi'/2$ per unit $x$ length, with nonzero coefficient.

**Mixed stress.** Instead choose a smooth interior $\phi(x,y)$ with $\partial_x\partial_y\phi$ nonzero somewhere. For $T=\phi\cos(kz)e_y e_y^T$ the planar solution for the cosine amplitude is a nonzero $h$ since the planar force has nonzero curl. Add symmetric mixed blocks $F_{hz}=F_{zh}^T=-h\sin(kz)$, with a sufficiently large constant isotropic background as before. The $zh$ pairing vanishes by planar solenoidality of $h$ and integration by parts. The $hz$ pairing with $\partial_z H_{T,h}$ is
$$
 \tfrac12 k\|h\|^2 + O(k^2)
$$
by (8). Changing the sine sign reverses this term. A quadratic estimate for all spanwise corrections would therefore be false even for smooth bounded amplitudes. For the mixed example only the planar block of $C$ and its mask are prescribed before adding the off-diagonals.

## 6. Measurement protocol and limits

Track an upstream $yy$ patch and a downstream $xx$ patch separately. Fix masks, record their derivatives, and use (4) over a residence interval including endpoints. Compare against the directly measured (2). Check (5), retaining acceleration. Resolve the signed contributions of $xx,xy,yy,xz,yz,zz$ by pairing each with the same adjoint field. The first three can also be predicted by (7) with (10). To assess the shear step measure in particular $C_{xy}\partial_y v_x$ in (3) for $i=x$. To assess alignment upstream, compare the other terms with the $yy$ extension demand. A small residual in one term does not certify the entire sequence. All inputs in these comparisons are fixed on the observed state. The tests do not predict how that state would reorganize after a change in the equations.

The mechanism is therefore constrained. Direct self-return of a matched normal excess cannot supply a positive net demand. A spatially redistributed planar return is possible subject to (10), and long spanwise waves alone do not suppress the mixed terms to second order. Determining which alternative occurs in the reported turbulence still requires the evolving fields or a separate dynamical construction.

## 7. Worked 3D case

The [additional calculation](experiment.md) implements (4), (5) and (10) with a specified smooth conformation and a short sPTT time evolution. The main measurement is contrast in the streamwise normal component with a midplane weight. Two initial states agreeing on the planar conformation have opposite instantaneous work. The positive-branch computation resolves which part pays for the measured growth during the chosen interval. The experiment is separate from any identification of the mechanism in a turbulent snapshot.
