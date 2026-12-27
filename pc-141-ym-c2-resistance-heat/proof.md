# A planar resistance law and a joint heat flow for long Wilson rectangles

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C2](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C2/) · Partial result

## 1. Statements

Use unit spacing, three dimensions, $SU(2)$, normalized trace $\operatorname{sc}U=\operatorname{ReTr}U/2$, one copy of each plaquette, product probability Haar reference and weight $\exp(\beta\sum_p\operatorname{sc}U_p)$, where $\beta=\beta_W=2b$. Use unit quaternions with the Euclidean metric ($1-\operatorname{sc}U=|1-U|^2/2$). The local Gibbs law means conditional Wilson resampling on any finite link set. It holds for every free-box thermodynamic limit by continuity of the finite conditional kernels. Write $W(R,T)$ for the normalized rectangular trace, with any origin and choice of the two coordinate axes. Put
$$
 K=\lfloor\beta^{1/40}\rfloor,\qquad
 \mathcal R(x)=\int_{[-\pi,\pi]^2}
 \frac{2-2\cos(p\cdot x)}{4-2\cos p_1-2\cos p_2}\frac{d^2p}{(2\pi)^2},
 \qquad a_R=\tfrac32\mathcal R(R e_1).
$$
This is resistance with unit edge conductance in the **two** transverse dimensions. Constants are uniform over states, translations and coordinate choices. We take $\beta$ sufficiently large.

**Theorem 1.** For $1\le R\le\sqrt K$ and **every** integer $T\ge1$, every Gibbs law satisfies
$$
 |\mu W(R,T)|\le \exp[-(a_R-C/K)T/\beta].                       \tag{1}
$$
For every translation-invariant Gibbs law there is also the lower bound
$$
 \mu W(R,T)\ge (1-C/K)\exp[-(a_R+C/K)T/\beta].                   \tag{2}
$$
The latter class includes actual subsequential limits of free cubes with suitably chosen origins receding from the faces. In that class the straight-line static energy $V_\beta(R)=\lim_{T\to\infty}-T^{-1}\log\mu W(R,T)$ exists in this range, and
$$
 |\beta V_\beta(R)-a_R|\le C/K,\qquad
 \beta R\,[V_\beta(R+1)-V_\beta(R)]\ \longrightarrow\ 3/(2\pi)   \tag{3}
$$
whenever $R\to\infty$, $R+1\le\sqrt K$ for the difference, while the first estimate holds throughout $1\le R\le\sqrt K$. The static limit is taken first. More explicitly in this growing range, with $\gamma$ the Euler constant,
$$
 b V_\beta(R)=\frac{3}{4\pi}\left(\log R+\gamma+\tfrac32\log2\right)
      +O(R^{-2}+K^{-1}).
$$
The energy refers to the spectral support seen by the straight line. For example $a_1=3/4$.

**Theorem 2.** Use any translation-invariant Gibbs law. Fix a transverse root $0$ and $m$ distinct nonroot sites $x_i$ with $|x_i|_\infty\le\sqrt K$. The number $m$ is fixed. Use coordinate paths between the root and the sites in the same order on every layer (horizontal, then vertical in the transverse plane). Transport all spatial links to time zero by straight temporal lines, giving arrays $X_n$. Let $p_z(X_n)$ be the inverse of the root-to-$z$ path product in that array. Write $p_{n,i}=p_{x_i}(X_n)$, $p_n=(p_{n,i})_i$ and $\mathcal F_0=\sigma(X_j:j\le0)$. The relative products $p_{0,i}^{-1}p_{T,i}$ are the actual loop holonomies based at the root, with the outward connector on the initial layer.

Let $D_{ia}$ denote differentiation by $p_i\mapsto p_i\exp(t I_a)$, where $I_1,I_2,I_3$ are the imaginary quaternion units. Define the heat semigroup $P_t$ on $SU(2)^m$ by its generator
$$
 \tfrac12\mathcal L=\tfrac12\sum_{i,j,a}\Gamma_{ij}D_{ja}D_{ia},
 \qquad
 \Gamma_{ij}=\tfrac12(\mathcal R(x_i)+\mathcal R(x_j)-\mathcal R(x_i-x_j)).
$$
Then uniformly over these sites and integer $T\ge\beta/\log\beta$,
$$
 \mathbb E\left\|\operatorname{Law}(p_T\mid\mathcal F_0)-P_{T/\beta}(p_0,\cdot)\right\|_{\rm TV}
 \longrightarrow 0.                                               \tag{4}
$$
Here TV is the supremum over events. The conditional-law assertion averages the error over the past. It does not bound the worst pinned history. Equivalently the conditional law of the relative products approaches the heat law started at the identity. For fixed sites, the processes $p_0^{-1}p_{\lfloor\beta t\rfloor}$, interpolated linearly in quaternion coordinates, converge in law on each compact time interval in the uniform topology to that diffusion started at the identity. No Markov property of the projected lattice observations is assumed.

In particular if $\mathcal R(R e_1)T/\beta\to u\in(0,\infty)$ in the window of (1), the rectangle holonomy tends in TV to ordinary $S^3$ heat measure at time $u$ with generator $\Delta/2$. Its mean trace tends to $e^{-3u/2}$. One may replace $\beta/\log\beta$ there by any fixed positive multiple, as the proof allows.

### Scope and antecedents

The original question asks for exponential decay in **area** at each sufficiently large fixed $b$ for **all** sizes and every free limit. Our estimate resolves the weak-coupling rate, including the bounded term inside a logarithmic estimate, on a growing but shorter width range. At fixed $b$, $K$ is fixed. Neither (1) nor the heat limit supplies the requested area law. We do not infer stationarity for a prescribed sequence of box centers.

* The direct C2 line [Yu #4731](https://github.com/OpenRSI-Foundation/physics-commons/issues/4731), [our #6645](https://github.com/OpenRSI-Foundation/physics-commons/issues/6645), [#7221](https://github.com/OpenRSI-Foundation/physics-commons/issues/7221) and [#8995](https://github.com/OpenRSI-Foundation/physics-commons/issues/8995) gives perimeter upper bounds with logarithmic gain and estimates toward Haar. The last reaches a logarithm truncated at $\beta^{5/16}$, with an additive constant inside the rate. We make no increase in that cutoff. We use Yu's conditional energy bound and keep two sources together through a transverse cut. For related three-dimensional lower bounds in periodic limits see [#6883](https://github.com/OpenRSI-Foundation/physics-commons/issues/6883), [#7229](https://github.com/OpenRSI-Foundation/physics-commons/issues/7229) and [#8672](https://github.com/OpenRSI-Foundation/physics-commons/issues/8672).
* For the joint score, variational comparison and force see [Kim #6377](https://github.com/hyungyu-kim-physics/pc-141-wilson-static-pair-release/blob/225049dd5cc8cae71137966579e85f4eae07703d/submission/PC-141-Final-Technical-Note.tex) and [our #6744](https://github.com/DTitovAI/physics-commons-research/blob/913d76aa61d363848f09b2c794050ea3eb408b42/pc-141-ym-c3-free-rectangles/4-static.md) in four dimensions. Also compare the four-dimensional perimeter limit [#6817](https://github.com/OpenRSI-Foundation/physics-commons/issues/6817). Here the individual Green functions diverge. We keep neutral planar differences, match the rate with vanishing **absolute** error in $\beta V$ and derive a joint conditional heat law by controlling time-odd errors. We claim no novelty for the physical prediction of a Coulomb term. For perturbative context see [Stahlhofen](https://arxiv.org/abs/1009.4237).
* The two groups of inputs taken from earlier proofs are specified below, with fixed versions. All remaining estimates are derived here. Our statements are mathematical weak-coupling limits of the isotropic Wilson measure at fixed spacing.

## 2. Planar comparison

Use $Q=[-K,K]^2\cap\mathbb Z^2$, the edge difference $\nabla u(zw)=u(z)-u(w)$ on positively oriented edges and counting norms. Let $D$ be the inverse graph Laplacian with zero rim (extended by zeros), $N$ the inverse on mean-zero functions with the free edges of $Q$, extended by zero on constants. For $d_i=\delta_{x_i}-\delta_0$ set
$$
 h_i=Dd_i,\qquad j_i=\nabla Nd_i,\qquad
 \Gamma^D_{ij}=d_j^t Dd_i,\quad \Gamma^N_{ij}=j_i\cdot j_j.
$$
The currents have $\nabla^*j_i=d_i$ including the rim. For $M=\max_i|x_i|_\infty\le\sqrt K$,
$$
 \Gamma^D\preceq\Gamma\preceq\Gamma^N,\quad
 |\Gamma^N_{ij}-\Gamma^D_{ij}|\le C_m M^2/K^2,\quad
 \tfrac18 I\preceq\Gamma,\qquad
 0\le D_{zw}\le C\log K .                                         \tag{5}
$$

Here are details including the boundary errors. The infinite plane potential $u_i$ is the inverse Fourier transform of $\widehat d_i/\lambda$, $\lambda=4-2\cos p_1-2\cos p_2$, an integrable function. Its gradient has Gram matrix $\Gamma$ by Parseval. The bound from below follows from $\lambda\le8$ and $\|\sum c_i d_i\|^2\ge\sum|c_i|^2$. Also $\mathcal R(x)\le C\log(2+|x|)$ by splitting at $|p|=1/(1+|x|)$. The variational supremum of $2\langle d,u\rangle-\|\nabla u\|^2$ for any combined dipole $d$ bounds the Dirichlet value from above on the plane and is bounded by the free value on restriction to $Q$. For the plane, completion of squares gives the value at its potential, also attained in the limit by the cutoffs below. Positivity of $D$ entrywise follows by the maximum principle. Its diagonal is bounded by the plane resistance from the site to any rim site since the latter is grounded in the test, giving the last bound by Cauchy–Schwarz.

For $|z|_\infty$ of order $K$ one has $|u_i(z)|\le CM/K$, $|\nabla u_i(z)|\le CM/K^2$, also with $K$ replaced by larger distances. Indeed telescope the source along $O(M)$ unit steps. Fourier coefficients of the multiplier with one or two unit differences over $\lambda$ decay as $C(1+|z|)^{-l}$ for $l=1,2$ differences. On a smooth dyadic partition about zero the piece at frequency $r$ is bounded after inversion by $C r^l(1+r|z|)^{-4}$ by scaling and integration by parts four times. The smooth remainder satisfies the same estimate at unit scale. Summation gives the bounds.

Multiply $u_i$ by a smooth cutoff equal to one on the inner half and zero outside the inner three quarters of $Q$, scaled from a fixed function. The gradient error has squared norm $O(M^2/K^2)$ by the preceding decay. Call the result $v_i$. The residual $e_i=d_i-\nabla^*\nabla v_i$ on the free square has sum zero, is supported in the transition band enlarged by one step and has size $O(M/K^3)$ pointwise by the product rule. As $\|N\|\le C K^2$ by the path graph cosine eigenvalues, $\|\nabla Ne_i\|^2\le CM^2/K^2$. Thus the free variational maximum exceeds the value at $v_i$ by at most this last amount. The Dirichlet maximum is at least the trial value. Positivity and the diagonal gap prove (5).

## 3. Upper bound for arbitrary Gibbs laws

At one time step condition on both spatial arrays $A,B$ and on the temporal links off the strict interior of $Q$. The temporal variables $V_z$ have conditional weights
$$
 \exp\left(\beta\sum_{zw}\operatorname{sc}(V_z B_{zw} V_w^* A_{zw}^*)\right)
$$
over the square edges touching the interior. Use a spatial coordinate tree gauge on the lower layer so $|A_{zw}-1|\le CK\delta$, where $\delta$ is the largest $|1-U_p|$ among bottom squares and crossing plaquettes here. Indeed each tree chord spans a strip of at most $K$ squares, and the metric is bi-invariant. The upper layer may be in any frame. Concretely, setting all links of this tree to one leaves only horizontal chords off the central row, each bounding such a strip with the tree. Use asterisks on expectations for this conditional law.

Let $S$ be the vector of derivatives of the log weight for left rotations of interior sites in the three unit directions. It has mean zero. Its second moment satisfies
$$
 \mathbb E_* SS^t\preceq \beta(D^{-1}\otimes I_3+C K\mathbb E_*\delta\, I)
$$
on the interior. For a test by imaginary quaternions $u_z$ vanishing on the rim, take minus the integrated second derivative along $\exp(tu_z)V_z$ by Haar integration by parts. With $Q'=V_z B_{zw}V_w^*A_{zw}^*$ and $v=\operatorname{Ad}_{A_{zw}}u_w$, each term divided by $\beta$ is the negative second derivative of $\operatorname{sc}(e^{tu_z}Q'e^{-tv})$. Its scalar contribution is $|u_z-v|^2\operatorname{sc}Q'$. The other term is bounded by $2|u_z||v||1-Q'|$. Replacing $v$ in the square by $u_w$ costs at most $CK\delta(|u_z|^2+|u_w|^2)$. This proves the form bound.

Put $x=Re_1$ and $U=V_x\otimes\overline{V_0}$ in the defining complex representation. For a unit vector $v$ put $w=\mathbb E_* Uv$ and let $J$ have columns the corresponding mean derivatives of $Uv$. Only the two source blocks are nonzero, given by the two triples of infinitesimal generators acting on $w$. Write $P=D\otimes I_3$. Since $\mathbb E_*[(Uv-w)S^t]=-J$, expanding the nonnegative second moment of $Uv-w+\beta^{-1}JPS$ gives
$$
 1-\|w\|^2\ge\beta^{-1}
 \left(\operatorname{Tr}(JPJ^*)-CK\mathbb E_*\delta\,\operatorname{Tr}(JP^2J^*)\right).
$$
Both triples have summed squared norm $3\|w\|^2$. The mixed real inner product is at least $-3\|w\|^2$ and $D_{0x}\ge0$. Hence the first trace is at least $3d^t Dd\,\|w\|^2$ for $d=\delta_x-\delta_0$. The second is at most $CK^2\log^2 K\,\|w\|^2$ by (5). Take the positive part of the coefficient using unitarity and use $\log(1+s)\ge s-s^2/2$ for $s\ge0$. It follows that
$$
 \|\mathbb E_* U\|\le
 \exp\left[(-a_R+C/K+CK^3\log^2 K\,\mathbb E_*\delta)/\beta\right].
$$

Apply this simultaneously on $T$ layers. Their free temporal links are conditionally independent because no plaquette joins two layers of temporal links. The loop is a real matrix element of the product between vectorized unitary connectors of Hilbert–Schmidt norm normalized to one. Changes of endpoint frames preserve the norms. With $\delta_l$ denoting the successive deviations, conditional Jensen leaves the factor
$\mathbb E\exp(s\sum_l\delta_l)$ with $s=C K^3\log^2 K/\beta$.

Use [Yu #4731, (23)](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C2/proof.md), whose $b$ is our $\beta$. For $E_L=\sum_{p\subset B_L}(1-\operatorname{sc}U_p)$ in a cube of radius $L$,
$$
 \log\mathbb E[\exp(\lambda E_L)\mid\text{exterior of }B_{2L^2}]
 \le C\lambda(L^{-1}+L^3/\beta),\qquad 0\le\lambda\le c\beta.
$$
This local estimate allows arbitrary pins, so the Gibbs specification suffices. Take $L=K^9$ and center at the root on each lower layer. Then $\delta_l\le C(L^{-1/2}+\sqrt L E_L)$. Color time steps modulo $q=5L^2+5$. For each color the buffers are disjoint. Apply Hölder over colors, then condition successively in each color with $\lambda=Cqs\sqrt L\le c\beta$. Since $L^4\le\beta$, the log of the extra factor is bounded by $CTs/\sqrt L\le CT/(\beta K)$. This proves (1) without any end loss.

## 4. Stationary cuts and corrected observables

Here and below impose translation invariance. We use the following precise facts from [our #10540, §§2 and 8](https://github.com/DTitovAI/physics-commons-research/blob/01d174118f8ae1fd487128a0d867106a580845ca/pc-141-ym-c4-shell-prediction/proof.md), based on the cut arguments of [Zhang #4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243) and [He #7938](https://github.com/OpenRSI-Foundation/physics-commons/issues/7938), [#7939](https://github.com/OpenRSI-Foundation/physics-commons/issues/7939) and the tilt in [#6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489). These are results for translation-invariant local Wilson laws, including mixtures, with coefficient $b=\beta/2$ on the full trace.

* Aligned arrays are stationary and reflection positive at every site and bond, with symmetric forms on arbitrary finite half tests. At a bond one can delete any finite set of crossing factors $\exp(\beta X_e\cdot Y_e)$ and retain positivity. Dots refer to quaternions. The future shift on the site-reflection Hilbert space is a positive self-adjoint contraction $B$. For single-slice observables the norm is the ordinary $L^2$ norm and $\langle F,B^n H\rangle=\mathbb E[F(X_0)H(X_n)]$ for real tests.
* For every finite $q\ge1$,
$\|X_{n+l,e}-X_{n,e}\|_{L^q}\le C_q\sqrt{l/\beta}$. In particular every unit plaquette has $\|1-U_p\|_{L^q}\le C_q/\sqrt\beta$ by using a suitable axis. The Frobenius distance used there equals $\sqrt2$ times quaternion distance.
* At each fixed coupling, for every open neighborhood of the compact set of translation-invariant Gibbs laws, at most $O(m_0^2)$ of the origins of a free cube of side $m_0$ give translated laws outside that neighborhood. Choosing central-half origins for shrinking neighborhoods and passing to a subsequence proves the free-limit assertion. There is no volume-uniform mixing assumption.

A useful consequence for consecutive arrays $X,Y$ and $\Delta=Y-X$ on finitely many links is
$$
 \beta\,\mathbb E[(v(X)\cdot\Delta)(v(Y)\cdot\Delta)]
 \le\mathbb E|v(X)|^2                                                   \tag{6}
$$
for continuous real vector fields of these links. Indeed after deletion the normalized crossing factor is $H=\exp(-\beta|X-Y|^2/2)$ up to a constant. Write it as the inner product of $L^2$-normalized Gaussian features proportional to $\exp(-\beta|z-X|^2)$. The mixed derivative in the feature directions $v(X),v(Y)$ equals $H$ times $\beta v(X)\cdot v(Y)-\beta^2(v(X)\cdot\Delta)(v(Y)\cdot\Delta)$. Its expectation under the deleted form is nonnegative by positivity on vector-valued tests (finite-dimensional approximation on the compact domain). Restore the kernel and apply Cauchy–Schwarz. This is the mixed derivative estimate of [#6744, (8)](https://github.com/DTitovAI/physics-commons-research/blob/913d76aa61d363848f09b2c794050ea3eb408b42/pc-141-ym-c3-free-rectangles/4-static.md) with the stationary cut input.

### The correction

Use the coordinate tree (first horizontal, then vertical from the root) to define $p_z$ for all $z\in Q$, with $p_0(X)=1$ when the subscript denotes a **site**. Below $p(X)$ is the tuple of selected sites. Write $C_e(X)=p_z(X)^* X_e p_w(X)$ for $e=zw$, and $c_e^a$ for its imaginary components. These are root-based loops. For real smooth $f$ on $SU(2)^m$, let $A_f=\|f\|_{C^3}$ with the supremum included and derivatives taken in the unit Lie directions. Put
$$
 F(X)=f(p(X))+\sum_{i,a,e}(D_{ia}f)(p(X))\,j_i(e)c_e^a(X).
$$
A subscript on $p_n$ without an argument indexes the layer of the whole tuple. A subscript on $p_z(X)$ with a layer argument indexes a site. The assertions needed, with $dp$ product probability Haar and $\|\,\|_2$ the probability norm, are
$$
 \|F-f(p)\|_2\le C_m A_f K^{-6},\qquad
 \beta\mathbb E|F(Y)-F(X)|^2\le
 \mathcal E(f)+C_m A_f^2/K,\qquad
 \mathcal E(f)=\int f(-\mathcal L f)\,dp .                          \tag{7}
$$
At a single time $p(X)$ indeed has law $dp$, by independent changes of frames at the distinct nonroot sites. The $\ell^1$ norm of each $j_i$ is at most $CK\sqrt{\log K}\le CK^2$ by (5). Each $C_e$ differs from 1 by $O_q(K/\sqrt\beta)$ by the tree strip and plaquette bounds, where $O_q$ means a bound in $L^q$. This gives the first estimate.

For differentiation fix the site frames at $X$ and write an infinitesimal link variation as $\dot X_e=p_z u_e p_z^* X_e$ with imaginary $u_e$. Put $\dot p_z=p_z q_z$. These are isometric coordinates on the tangent spaces. Each $q_z$ is a signed sum of the $u_e$ along its tree path (with negative sign for an outward positively traversed edge), by the tree identities $C_e=1$. In particular its operator norm is $O(\sqrt K)$. Differentiating the chord gives
$$
 \dot C_e=(u_e-q_z) C_e+C_e q_w.
$$
Replacing $C_e$ by 1 and dropping terms containing an undifferentiated $c_e^a$ in the differential leaves
$$
 J_0 u=\sum_{i,a,e}(D_{ia} f)(p(X))\,j_i(e)\,u_e^a .
$$
Indeed the term from $-q_z+q_w$ cancels the original differential of $f$ by the exact divergence of $j_i$. With $J(X)$ the true differential after orthogonal tangent projection, the row norm of the difference from $J_0$ in these frames is $O_2(C_m A_f K^4/\sqrt\beta)$ by the preceding bounds. The expectation of $|J_0|^2$ is the gradient form with matrix $\Gamma^N$. By (5) it differs from $\mathcal E(f)$ by at most $C_m A_f^2/K$.

For clarity on Taylor errors, join corresponding links by shortest great circle arcs of constant speed. Each speed is bounded by $C|\Delta_e|$, the acceleration by $C|\Delta_e|^2$, and at either end the difference of the forward velocity from the projected chord is at most $C|\Delta_e|^2$. Along any one tree path or chord loop the first derivative is bounded by the sum of speeds and the second by a constant times its square. The $L^4$ norm of such a sum is at most $CK/\sqrt\beta$. Applying the product rule to $F$ and summing the current coefficients gives, with $D_F=F(Y)-F(X)$,
$$
 \|D_F-J(X)\Delta\|_2+\|D_F-J(Y)\Delta\|_2
 \le C_m A_f K^4/\beta .
$$
For $x=J(X)\Delta$ and $y=J(Y)\Delta$ exchange symmetry gives $\mathbb E x^2=\mathbb E xy+\tfrac12\mathbb E(x-y)^2$. Apply (6) and the Taylor estimates. Since $\sqrt\beta\ge K^{20}$ and $\mathbb E |J_0|^2\le C_m A_f^2\log K$, this proves (7).

## 5. Long times and the static force

Take a single endpoint $x=Re_1$ and use all four real coordinates of $p=p_x$ in (7). Then $\mathcal Lp=-3\mathcal R(x)p$ and $\langle p,B^T p\rangle=\mu W(R,T)$. With $s=F/\|F\|_2$ in the vector-valued reflection space,
$$
 \|s-p\|_2\le CK^{-6},\qquad
 \langle s,Hs\rangle\le a_R+C/K,\qquad H=\beta(1-B).
$$
Indeed the form is half the scaled squared increment, and $a_R=O(\log K)$. Restrict the spectral measure of $p$ to $H\le K^2$ using the projection $Q_*$. The discarded mass is at most $C\log K/K^2$ by the form bound for $s$ and norm closeness. Also
$$
 \langle p,H Q_* p\rangle\le \langle s,Hs\rangle+2K^2\|p-s\|_2 .
$$
Thus the conditional mean energy after restriction is at most $a_R+C/K$, since $(\log K)^2/K^2=O(1/K)$. Use Jensen on $(1-H/\beta)^T$ on this part and positivity on the rest. The logarithmic expansion with $\log^2 K/\beta=O(1/K)$ gives (2), uniformly even for arbitrarily large $T$. The spectral cutoff prevents an additive error from hiding a smaller decay rate. Taking $T$-th roots of the moments gives the supremum of the spectral support of $B$ in $p$, positive by (2). This proves the energy estimate of (3).

For the difference, integrate the axial Fourier variable or solve the scalar resolvent recurrence at fixed transverse frequency $q$. With $\cosh\alpha=2-\cos q$,
$$
 \mathcal R((R+1)e_1)-\mathcal R(Re_1)
 =\int_{-\pi}^{\pi} \frac{e^{-R\alpha}(1-e^{-\alpha})}{\sinh\alpha}\frac{dq}{2\pi}.
$$
Indeed the axial inverse kernel at $q\ne0$ is $e^{-|R|\alpha}/(2\sinh\alpha)$, verified by substitution. Since $\alpha\sim |q|$ at zero and $\alpha\ge c|q|$, rescaling $q$ by $1/R$ gives $1/\pi$ after multiplication by $R$. The differentiated error costs $O(R/K)$. This proves the second assertion of (3). Symmetry of the Fourier integral gives $\mathcal R(e_1)=1/2$ directly.

To check the constant independently, the same axial inversion gives
$$
 \pi\mathcal R(Re_1)=\int_0^\pi\frac{1-e^{-R\alpha(q)}}{\sinh\alpha(q)}\,dq .
$$
Subtract the integral of $(1-e^{-Rq})/q$, which equals $\log(R\pi)+\gamma+O(e^{-\pi R}/R)$ by the integral representation of Euler's constant. In the difference the exponential terms contribute $O(R^{-2})$ because $\alpha=q+O(q^3)$, $1/\sinh\alpha=1/q+O(q)$ and $\alpha\ge c q$. The remaining constant follows from
$$
 \int_\epsilon^\pi\frac{dq}{\sinh\alpha}
 =\int_{\sin(\epsilon/2)}^1\frac{dt}{t\sqrt{1-t^4}}
 =\tfrac12\operatorname{arcosh}(\sin^{-2}(\epsilon/2))
 =-\log\epsilon+\tfrac32\log2+o(1).
$$
This yields the expansion in §1 using $b=\beta/2$. In particular the coefficient of $\log R$ in $bV_\beta$ agrees with the benchmark discussed in [#8672, Theorem 4 and following comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/8672). There the displayed periodic-limit estimate for the short side below the stated cutoff uses the much larger prefactor $1610$ multiplying $\log(2+R)$ in the upper estimate for $b V_\beta$.

## 6. A time-odd error with a sign at every separation

The static argument alone does not identify the joint distribution. Keep the $m$ paths of §4. Define $\mathcal L_D$ using $\Gamma^D$ in place of $\Gamma$. For two aligned layers put
$$
 \ell(X,Y)=\beta\sum_e X_e\cdot Y_e,\qquad
 u_z^{ia}(X)=h_i(z)\operatorname{Ad}_{p_z(X)}I_a .
$$
Only edges touched by a rotation need be included in the sum. Write $\partial_Y(u)$ for the derivative under $Y_{zw}\mapsto e^{t u_z}Y_{zw} e^{-t u_w}$, acting with the displayed vector fixed at the evaluation point. We identify an imaginary quaternion with a tangent direction at the identity. Use the scalar
$$
 A(X,Y)=-\sum_{i,a} (D_{ia} f)(p(X))\,\partial_Y(u^{ia}(X))\ell(X,Y).
$$
For any bounded past test $Z$ through the first layer, the exact identities are
$$
 \mathbb E[Z A(X,Y)]=0,\qquad
 \mathbb E[Z A(Y,X)]=-\mathbb E[Z(\mathcal L_D f)(p(Y))].          \tag{8}
$$
We use these with the alignment reference at time zero and the first layer at any time $j\ge0$.

To verify (8), condition on all links except the temporal links of the cut at the interior sites. Left translations of these links, in the frame transported to the first layer, induce precisely the vertex rotations of $Y$ and all later layers. They leave the past fixed. Only the crossing action changes, with log weight $\ell$ up to a constant. Thus the first score has conditional mean zero. For the second identity use invariance of $\ell$ under simultaneous identical vertex rotations to replace the derivative on $X$ by minus that on $Y$. Integrating the resulting positive log derivative by parts differentiates both the coefficient and the field of axes, with a minus sign. In detail, in the fixed left-translation frame at site $z$ (flows by left multiplication), each component vector $\operatorname{Ad}_{p_z(Y)} I_a$ has divergence zero there. For nonroot $z$, changing that temporal link acts on $p_z(Y)$ by left multiplication, and the derivative of the component in direction $I_c$ is the $I_c$ component of $[I_c,\operatorname{Ad}_{p_z(Y)} I_a]$, zero. At the root $p_z(Y)=1$. Equivalently the simultaneous field rotates each of its own axes along itself. For the coefficient, the path from $x_j$ to the root transforms at its endpoints. The infinitesimal change of $p_{x_j}(Y)$ is
$$
 (h_i(x_j)-h_i(0))p_{x_j}(Y) I_a=\Gamma^D_{ij}p_{x_j}(Y) I_a.
$$
This proves (8), first on finite tests and then by bounded approximation. In particular the root contribution is essential.

Write $\mathcal E_D(f)=\int f(-\mathcal L_D f)\,dp$. There is the variance estimate
$$
 \beta^{-1}\mathbb E A(X,Y)^2\le\mathcal E_D(f)+C_m A_f^2/K .        \tag{9}
$$
Indeed condition as above. The combined field $\sum (D_{ia} f)(p(X))u^{ia}(X)$ is fixed during this integration. In the tree frames of $X$ it has values $\sum(D_{ia} f)(p(X))h_i(z)I_a$, with squared gradient norm equal to the pointwise Dirichlet form of $f$ with matrix $\Gamma^D$. The Hessian estimate of §3 applies in exactly these frames. The sum of squared field norms is at most $C_m A_f^2K^2\log^2 K$ by (5). The maximal deviation $\delta$ there has expectation at most $CK^2/\sqrt\beta$ by summing individual plaquette bounds. Thus the cost in (9) beyond the Dirichlet form is at most $C_m A_f^2 K^5\log^2 K/\sqrt\beta$.

Define $A^-=(A(X,Y)-A(Y,X))/2$ and
$$
 r(X,Y)=F(Y)-F(X)-A^-/\beta .
$$
By exchange symmetry and (8),
$$
 \mathbb E[D_F A^-]=\mathbb E[F(X) A(Y,X)]
 =-\mathbb E[F(X)(\mathcal L_D f)(p(Y))]
 =\mathcal E_D(f)+O(C_m A_f^2/K).
$$
For the last step, $\|F(X)-f(p(Y))\|_2\le C_m A_f(K^{-6}+K/\sqrt\beta)$ by (7) and the path increments, and $\|\mathcal L_D f\|_\infty\le C_m A_f\log K$. Antisymmetrization is a contraction. Using (5), (7) and (9) in the square gives
$$
 \beta\mathbb E r^2\le C_m A_f^2/K .                                 \tag{10}
$$
For $r_j=r(X_j,X_{j+1})$ and $j<l$, reflect the earlier bond into the later one about time $(j+l+1)/2$. The order of its arguments reverses, so reflection positivity gives $\mathbb E r_j r_l\le0$, including adjacent bonds with a shared site. Thus for **nonnegative** weights
$$
 \left\|\sum_j w_j r_j\right\|_2^2\le
 \frac{C_m A_f^2}{\beta K}\sum_j w_j^2.                              \tag{11}
$$
Simply summing absolute errors over order $\beta$ steps would fail.

## 7. From modes to conditional laws

On product Haar, $\mathcal L$ is symmetric elliptic by (5), and its heat semigroup commutes with left multiplication in every factor. First let $-\mathcal L f=\lambda f$ with $\lambda>0$. For $|Z|\le1$ measurable through time zero, write $g_j=\mathbb E[Z f(p_j)]$, $e_j=\mathbb E[Z(F(X_j)-f(p_j))]$. By (8),
$$
 (1+\lambda/(2\beta))g_{j+1}
 = g_j+ e_j-e_{j+1}+\mathbb E[Z r_j]+O(C_m A_f/(\beta K)).
$$
Indeed the score difference gives $+\mathcal L_D f$ at the next layer divided by $2\beta$, and (5) bounds the cost of replacing $\mathcal L_D$. Iterate with $q=(1+\lambda/(2\beta))^{-1}$ and weights $w_j=q^{T-j}$. The $e$-terms cost at most $2\sup|e_j|$ by summation by parts. Both $\sum w_j^2$ and $\sum w_j$ are at most $2\beta/\lambda$. Use (11) and Cauchy–Schwarz before taking the supremum over past tests. The lower spectral bound $\lambda\ge3/8$ follows by (5) and the unit $S^3$ gap. We obtain
$$
 \mathbb E\left|\mathbb E[f(p_T)\mid\mathcal F_0]-
 e^{-\lambda T/(2\beta)} f(p_0)\right|
 \le C_m A_f (K^{-1/2}+\lambda/\beta).                              \tag{12}
$$
Here $\sup_{T\ge1}|(1+s)^{-T}-e^{-Ts}|\le C s$ follows from $s-\log(1+s)\le s^2/2$ and $Ts e^{-Ts/2}\le C$ for $0<s\le1$, with the trivial estimate for $s>1$. Constant modes are exact.

### The high modes

We give details to control conditional TV even as the heat time shrinks. Use the standard Peter–Weyl decomposition of $SU(2)$. The irreducible of highest weight $n\ge0$ is the $n$th symmetric power with dimension $n+1$ and negative Laplace eigenvalue $-n(n+2)$ in the present sign convention for $\Delta$. Indeed the sum of squares of the three quaternion generators is central and its value follows on the highest weight vector (equivalently the highest coefficient is a homogeneous harmonic polynomial of degree $n$ on $\mathbb R^4$). Each generator has norm at most $n$ by the tensor power model. For a multi-index $\mathbf n=(n_i)$ put $N_*=\max n_i$ and $d=\prod_i(n_i+1)$. The block of matrix coefficients has dimension $d^2$ and is invariant under $\mathcal L$. It admits a real orthonormal eigenbasis, since the block is closed under conjugation. Its eigenvalues for $-\mathcal L$ satisfy
$$
 \tfrac18\sum_i n_i(n_i+2)\le\lambda
 \le C_m\log K\sum_i n_i(n_i+2).
$$
For each Haar unit vector in that block $A_f\le C_m d(1+N_*)^3$ by writing it as $\sqrt d$ times a Hilbert–Schmidt unit linear combination of entries and differentiating the unitary matrices. In particular its supremum is at most $d$.

Condition now on all original links except the $T$ temporal links in the column at an observed site of maximal weight. This reveals the aligned past, the full root transport, the raw spatial connectors at time $T$ and all other observed endpoint transports. The free links are conditionally independent, since each crossing plaquette uses only one of them. A single such link $V$ has density proportional to $\exp(\beta h\cdot V)$ for a real quaternion vector $|h|\le4$. In representation $\rho_n$,
$$
 \|\mathbb E_*\rho_n(V)\|
 \le (1+n(n+2)/(4\beta))^{-1/2}.                                    \tag{13}
$$
Indeed each directional score for left multiplication by a quaternion unit has variance at most $4\beta$ by the expected negative second derivative, and the same holds as a matrix bound. For a unit input, the three mean derivative columns of the output have total squared norm $n(n+2)$ times the squared norm of its mean. Projection as in §3 with scalar matrix $(4\beta)^{-1}I$ yields (13). Taking the product and conditioning back gives an absolute bound for each conditional block coefficient of a unit $f$ by
$$
 d(1+N_*^2/(4\beta))^{-T/2}.
$$
For the heat law the corresponding eigenbasis bound is $d e^{-T N_*^2/(16\beta)}$.

Sum the expected absolute coefficient differences over the orthonormal basis. Each basis function has Haar $L^1$ norm at most one. Up to $N_*\le(\log\beta)^2$ this sum tends uniformly to zero by (12), since only fixed powers of logs multiply the errors. Above this threshold and up to $\sqrt\beta$, both bounds are at most $d\exp(-c N_*^2/\log\beta)$ when $T\ge c_0\beta/\log\beta$, for any fixed $c_0>0$. Above $\sqrt\beta$ use half the column exponent for a factor $(5/4)^{-T/4}$ and the rest for $(1+N_*^2/(4\beta))^{-l}$ for an arbitrarily large fixed $l$. These bounds sum to $o(1)$ even with the polynomial multiplicities. The expansions define the conditional densities in $L^1$ for large $\beta$ by absolute summability and density of the matrix coefficients in continuous functions. This proves (4) and the extension to $c_0$. Left invariance gives the assertion for relative products.

### Paths

The aligned arrays indexed by all integer layers are stationary as recalled in §4. Thus (4) applies at later deterministic starting layers with their entire past. Iterating at a fixed finite set of distinct rescaled times gives the heat process finite-dimensional laws by conditioning, using the continuity of the heat kernels for positive time. For fixed sites the path products have fourth moments of their increments bounded by $C(|j-l|/\beta)^2$ by the strip estimate of §4 and telescoping the finitely many links. Linear interpolation gives the bound $C|t-s|^2$ at arbitrary times, by considering fractions of one step and the intervening full steps separately. The fourth-moment tightness criterion gives convergence in the uniform topology. Multiplication by the random inverse initial tuple is continuous and removes the initial frame. Finally $\mathcal R(x)\le C\log(2+|x|)$ ensures the positive-time single-loop specialization in §1 falls within (4) with some $c_0>0$.

## 8. Limit of this argument

A reason to keep the shared data can be seen in a single layer. At three consecutive transverse sites take the top and bottom spatial links there to be identities. The strip matrices are $V_0 V_1^*$ and $V_1 V_2^*$. Pin $V_0=V_2=1$, the other two neighboring temporal links to $-1$ and their spatial connectors to identities. The local weight of $V_1$ is constant. Both conditional means vanish while the product is identically 1. The strict discrepancy persists in neighborhoods of positive probability by continuity and full local support. This only obstructs multiplying separate strip averages. The joint test recovers the resistance of a pair, which grows logarithmically. A uniform estimate linear in separation at arbitrarily large widths, or another mechanism for the fixed-coupling area law, remains open. So do YM-C2 and PC-141.
