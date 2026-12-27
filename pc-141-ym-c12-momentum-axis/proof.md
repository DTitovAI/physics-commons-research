# The energy edge on a momentum axis of four-dimensional Wilson theory

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C12](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C12/) · Partial result

## 1. Statement

Take $N=2,3$, spacing one and isotropic Wilson weight $\exp(b\sum_p\operatorname{ReTr} U_p)$, with one copy of each elementary square and product Haar reference. Thus $\beta_W=Nb$. Fix $b>0$ first. Use a translation-invariant mixing Gibbs state on $\mathbb Z^4$ with physical coordinate site and bond reflection positivity and diagonal reflection positivity and symmetry for $x_0+x_1=n$, all integers $n$. Section 2 gives such states at each coupling by phase selection from a particular periodic geometry. Only one pair of directions is needed.

Let $T$ be the time transfer, $U_j$ the spatial shifts and $\Omega$ the constant vector in the physical site space. On $\Omega^\perp$ take the **closed joint support** of $(T,U_1,U_2,U_3)$, writing $\lambda=e^{-E}$ and $U_j=e^{ip_j}$ in spectral coordinates. Let $\Sigma$ be its finite-energy part, $m=\inf_\Sigma E$ and
$$
 d(q)=\inf\{E:(E,q,0,0)\in\Sigma\},\qquad -\pi\le q\le\pi .
$$
The infimum of the empty set is infinity. A point of support means that every open neighborhood has nonzero projection. No point eigenvector or isolated particle branch is claimed. All three momenta are for **unit translations**.

**Theorem.** The following hold in the same state.

1. On the entire joint spectrum,
   $$
   E\ \ge\ g(p_1)=\operatorname{arcosh}((4-\cos p_1)/3)
       =2\operatorname{arsinh}(|\sin(p_1/2)|/\sqrt3).                 \tag{1}
   $$
2. If $s>0$ occurs at any momentum, put $h=\min(s,1)$. For **every** $|q|\le h/100$ there is a point $(E,q,0,0)\in\Sigma$ with
   $$
                           h/4\le E\le16s .                           \tag{2}
   $$
3. Whenever $m\le1$, including $m=0$,
   $$
   \boxed{\quad\max(m,g(q))\le d(q)\le16m+1600|q|\quad} .             \tag{3}
   $$
   Also $m\le d(0)\le2m$. For large $b$ in the phases of Section 2, $m\le C_N/\sqrt b$ by Section 7. Thus $d(q)$ is of order $|q|$ on $b^{-1/2}\le |q|\le\pi$, uniformly in these phases.

For the scale $F_N(b)=\exp[-b/(4b_0)](b/(2b_0))^{51/121}$, $b_0=11N/(48\pi^2)$, (1) gives a lower bound $F_N(b)/\pi$ on the full projection $|p_1|\ge F_N(b)$ since $g(p)\ge|\sin(p/2)|\ge |p|/\pi$ on this circle. The first inequality follows by concavity on the sine variable and $g(\pi)=\log3$. The unresolved lower bound is confined to the strip $|p_1|<F_N(b)$. Equation (3) identifies the mass scale as the only undetermined scale in the axis comparison. Neither the positivity of $m$ nor the two requested bounds on $m/F_N$ follow.

## 2. States and inputs

Here are the two state-selection inputs. The additional trial estimate used for the large-$b$ application is discussed in Section 7.

* Use the coordinate reflection theorem of [Jinbo Zhang, #4243, “Coordinate reflections in translation-invariant states”](https://github.com/powerofjinbo/wilson-perimeter/blob/38a7c57fc115c9e8701e7adc8912a5fde8c98c05/submission/wilson_perimeter.tex). It applies to translation-invariant Wilson DLR laws for compact connected groups with faithful defining representation, in particular the two groups here. In each direction it gives site and bond positivity for consecutive arrays of transverse links in temporal gauge and hence for gauge-invariant cylinders. We use also the insertion lemma there in Section 7.
* Use [Jinchen He, #7939, §§1 and 6](https://github.com/Greyyy-HJC/PC-141-C5/blob/36625635d8dd14b231e016438201739abb375f28/README.md) for extremality and mixing of almost every translation-ergodic component of a translation-invariant Wilson DLR law. This part of that theorem is independent of the choice of periods.

Choose the periods of [#4243](https://github.com/OpenRSI-Foundation/physics-commons/issues/4243),
$$
 L(e_0+e_1),\quad L(e_0-e_1),\quad Le_2,\quad Le_3.
$$
Take any local subsequential limit as $L\to\infty$. Compactness, divergence of the shortest period and continuity of each finite conditional kernel give a translation-invariant DLR law. The coordinate $x_0+x_1$ is periodic modulo $2L$. The reflection fixes both seams $n,n+L$ pointwise modulo the periods. With the seam links fixed, each straddling square contributes a kernel $\exp(b\operatorname{ReTr} AB^*)$ between the two paths joining its seam vertices. Its real-coordinate series is a sum of squares in the reflection form. The other weights either belong to one half with a reflected mate or are shared. This proves reflection positivity and symmetry, retained for every fixed local test in the limit.

For precision, diagonal positivity survives selection. An invariant bounded random variable $w$ can be approximated in $L^2$ of the probability law by uniformly bounded cylinders translated arbitrarily far into one half-space, by translation invariance of $w$ and the law. The diagonal reflection $\theta$ acts as a unitary involution on the invariant subspace. Positivity applied to these approximants gives $\langle w,\theta w\rangle\ge0$, so this involution is the identity there. Applying positivity to the products of the approximants with any half-space test inserts $|w|^2$ in the reflection inequality. Invariance localizes as well. Disintegrate over the invariant sigma field, using countably many dense tests and all integer cuts. Almost every component has the required diagonal properties. Take one such mixing component. The coordinate theorem applies directly to it. This construction does not identify it with an unconditioned rectangular periodic limit. Nor does it supply simultaneous diagonal positivity for every pair.

In direction $i$ the site inner product on future cylinders is $\mu(\overline{\theta_i F}G)$, where reflections act linearly on functions by pullback and $\theta_i$ reflects through zero. Forward translation is symmetric and nonnegative by the two axial cuts. Iterating Cauchy–Schwarz on $\|T_i^n[F]\|^2\le\|[F]\|\,\|T_i^{2n}[F]\|$ and using the ordinary probability norm bound gives a contraction. The transverse translations are commuting unitaries. Gauge-invariant future cylinders are dense by construction. Mixing in time and $T^n\to{\bf1}_{\{1\}}(T)$ give a simple vacuum. We allow $\lambda=0$ at the support level throughout. Section 7 also records injectivity for the Wilson realization.

## 3. From one diagonal cut to a support inequality

Work first in the full physical space, including $\Omega$, and put $U=U_1$. Write $C_k$ for the Chebyshev polynomial with $C_k(\cos x)=\cos(kx)$ and set
$$
 P_k(z)=C_k\left((4-(z+z^{-1})/2)/3\right).
$$
It is a real symmetric Laurent polynomial of radius $k$. On the circle $P_k(e^{ip})=\cosh(k g(p))$. For $E\ge0$,
$$
 |P_k(e^{-E})|\le \exp\{k H(E)\},\qquad
 H(E)=\begin{cases}
 0&\cosh E\le7,\\
 \operatorname{arcosh}((\cosh E-4)/3)&\cosh E>7 .
 \end{cases}
$$
In the second case $H(E)\le E-\log3$ by comparison of coshes. Also $\max g=\log3$.

Let $F$ be any gauge-invariant future cylinder with $|x_1|\le w$ on its support, counting both endpoints of each link. Use $n=k+w+1$, $X=P_k(U)F$, $A=\theta_0 X$, $B=\tau_0^{2n}X$, where $\tau_i$ denotes translation of supports. They lie on opposite sides of $x_0+x_1=n$. Denote that reflection by $D_n$, mapping $(t,x)$ to $(n-x,n-t)$. Diagonal Cauchy–Schwarz gives
$$
 \langle [X],T^{2n}[X]\rangle
 \le\big(\mu(\overline A D_n A)\,\mu(\overline {D_n B}B)\big)^{1/2}. \tag{4}
$$
Each factor on the right is bounded by
$$
 \|F\|_\infty^2\ \big\|P_k(U)\,T^{n-w}P_k(T)\big\|.                 \tag{5}
$$
Indeed $D_n A$ is $D_0\theta_0 F$ shifted by $(n,n)$ with the polynomial now in time, since the spatial shifts become negative time shifts. Use the future vector of $\tau_0^w D_0\theta_0 F$ as second argument and $[F]$ as first, retaining the spatial polynomial on the latter. There is an extra unitary $U^n$. For the second factor translate both entries back by $2n$ in time. Reflecting the earlier entry through time zero gives $\theta_0 D_0 F$ shifted by $(n,-n)$ with time polynomial, so use $\tau_0^w\theta_0 D_0 F$ and the opposite spatial shift. Each polynomial in time is symmetric under inversion. In both cases $T^{n-w}P_k(T)$ is an ordinary polynomial vanishing at zero. This derivation needs no reflection parity of $F$.

Let $L$ be the supremum of $g(p_1)-E$ on the finite-energy full joint support. It is nonnegative because of the vacuum. For $\cosh E\le7$, $g+H-E\le L$. For $\cosh E>7$, $g+H-E\le0$. Thus (5) is at most $\|F\|_\infty^2 e^{kL}$. On the left of (4) the spectral integrand is at least
$$
 \tfrac14 e^{-2(w+1)E}\exp\{2k(g(p_1)-E)\}.
$$
If $L>0$, an open part of the support has $g-E>3L/4$ and bounded $E$. Its projection is nonzero on some fixed $[F]$ by density. Letting $k$ grow for this cylinder contradicts (4). This proves (1). Interchanging the roles of directions 0 and 1 in the proof gives the same inequality for the spatial transfer $T_1$ with transverse frequency $\omega$ in the old time direction. In particular
$$
                   |1-e^{i\omega}|\le2E_1 .                          \tag{6}
$$

For example, for any finite family $v_i$ in the physical space, the Gram matrix of $(1-T)^{-2}(1-U_1^a)^2 v_i$ is bounded above by $256a^4$ times the original Gram matrix, $a$ a positive integer. Use (1), $1-e^{-E}\ge 1-e^{-g}\ge g/2$ for $0\le g\le\log3$ and $|1-e^{ia p}|\le2a g(p)$. Define the multiplier to be zero on the stationary part. This controls arbitrary cancellations after the indicated differences. The unfiltered inverse fourth moment is a different question.

## 4. Adding points of support

For mixing laws the sum of any two **positive finite** energy-momentum points belongs to $\Sigma$, adding momenta modulo $2\pi$. Complex conjugation on physical vectors also gives $(E,-p)$ whenever $(E,p)$ belongs.

Here are details of the addition step. For future cylinders $F,G$ use $F\,\tau_2^a G$ and let $a\to\infty$. Every joint moment $\lambda^n e^{ip\cdot x}$, $n\ge0$, $x\in\mathbb Z^3$, of the vector measure tends to the product of the two moments. Indeed the site formula pairs each cylinder with its own time-reflected copy and fixed translate, and these two fixed composite functions separate in direction 2. Use mixing, including for the zeroth moment. By polynomial and trigonometric density on the compact joint parameter space the limiting measure is the image of the product under $(\lambda,p),(\lambda',p')\mapsto(\lambda\lambda',p+p')$. The full closed joint support carries this limit. Each neighborhood of either input point has positive weight for a suitable cylinder by density, so the product point is in full support, and positive energy excludes the vacuum. This proof gives inclusion of supports only.

## 5. A time filter whose momentum measure is almost a short polynomial

Fix a spectral energy $s>0$, $h=\min(s,1)$. Write
$$
 f_s(E)=e^{-E/(2s)}(1-e^{-E}).
$$
Since $1-e^{-s}\ge h(1-e^{-1})$, $f_s(s)>h/3$. Choose a bounded gauge-invariant future cylinder $F$ with nonzero spectral weight on an open interval about $s$ where this strict inequality holds. For $k\ge1$, $n_k=\lceil k/s\rceil$, let $\rho_k$ be the spatial spectral measure of
$$
                 T^{n_k/2}(1-T)^k [F].
$$
It is the spatial marginal with weight $e^{-n_k E}(1-e^{-E})^{2k}$. The half power is defined spectrally, so that the squared norm uses only an integer lag. Write $A$ for the compact spatial projection of $\Sigma$ restricted to $h/8\le E\le8s$. Then
$$
 \liminf_k\|\rho_k\|^{1/(2k)}\ge h/3,\qquad
 \limsup_k \rho_k(A^c)^{1/(2k)}\le h/6 .                            \tag{7}
$$
Here and below the norm of a measure is its full variation. The rounding factor is bounded below on a bounded interval around $s$. Outside the band the filter is at most $h/8$ at the low end. At the high end, for $s\le1$ use $E e^{-E/(2s)}\le8s e^{-4}$, for $s>1$ use $e^{-4}$. Both are below $h/6$. The zero transfer value contributes nothing.

Translate $F$ spatially so that its direction-1 support is in $[0,w]$. Write $p=(u,y)$ with $y\in\mathbb T^2$, and put
$$
 \sigma_{k,x}(dy)=\int e^{ixu}\rho_k(du,dy).
$$
The important bound, uniform in the time lag, is
$$
 \|\sigma_{k,x}\|\le \|F\|_\infty^2
             \left(\frac{4k}{e(|x|-w)}\right)^{2k},\qquad |x|>w .      \tag{8}
$$
Indeed for positive $x>w$ and $z\in\mathbb Z^2$, expand $(1-T)^{2k}$ binomially in the Fourier coefficient at $(x,z)$. Each lag $n_k+j$ gives the probability pairing of $\theta_0 F$ and the translate of $F$ by $(n_k+j,x,z)$. In the site space using **direction 1** as time these sum to
$$
 \left\langle [\tau_1^w\theta_1\theta_0 F]_1,\,
 T_1^{x-w} V_0^{n_k}(1-V_0)^{2k} V_\perp^z [F]_1\right\rangle .
$$
Here $V_0,V_\perp$ are transverse unitary shifts on that space. For any bounded multiplier of $y$ of modulus at most one the joint spectral theorem bounds the pairing by the product of the vector norms times
$\sup_{a\ge0}e^{-(x-w)a}(2a)^{2k}$ by (6). Uniqueness of Fourier coefficients identifies the measures in $y$, giving (8). The negative coefficients are conjugates. Keeping $y$ as a measure is essential for obtaining both remaining momenta exactly zero.

With normalized Haar measure $du/(2\pi)$ put $M=w+\lceil12k/h\rceil$ and truncate,
$$
 \nu_k(du,dy)=\frac{du}{2\pi}\sum_{|x|\le M} e^{-ixu}\sigma_{k,x}(dy).
$$
The full series converges in variation by (8) and gives $\rho_k$ by Fourier uniqueness. Summation of (8) by the integral from $M-w$ to infinity yields
$$
 \|\nu_k-\rho_k\|\le 2\|F\|_\infty^2\,\frac{M-w}{2k-1}
 \left(\frac{4k}{e(M-w)}\right)^{2k}.
$$
The upper $2k$-th root limit is at most $h/(3e)<h/6$.

## 6. Momentum overlap

Suppose $0<q\le h/100$ and $A$ is disjoint from its translate by $(q,0,0)$. We need the following elementary inequality on the circle. For each section $S=\{u:(u,y)\in A\}$ and every trigonometric polynomial $P$ of degree at most $M$,
$$
 \|P\|_\infty\le 5\frac{1+r}{1-r}\,e^{10Mq}
       \int_{S^c}|P(u)|\,\frac{du}{2\pi},\qquad r=e^{-q}.           \tag{9}
$$
Assume $P\ne0$. Let $Q$ be the ordinary polynomial of degree at most $2M$ determined by $Q(e^{iu})=e^{iMu}P(u)$. Its maximum modulus on radius $r$ is at least $r^{2M}\|P\|_\infty$, by applying the maximum principle to $Q(z)/z^{2M}$ on the exterior disk. Take Poisson probability $\omega$ from a maximizing point. Densities at angles separated by $q$ have ratio at most 4, since the ratio of distances to that point is at most $1+r q/(1-r)\le2$. In fact one can rotate the interior point by $q$ with the boundary point held fixed. Since $S+q\subset S^c$, $\omega(S^c)=a\ge1/5$. Subharmonicity of $\log|Q|$, followed by Jensen on $S^c$, gives
$$
 -2Mq\le\int\log(|P|/\|P\|_\infty)\,d\omega
 \le a\log\left(\frac{\int_{S^c}|P|\,d\omega}{a\|P\|_\infty}\right).
$$
Zeros on the boundary are harmless by integrability of their logarithms. The Poisson density is at most $(1+r)/(1-r)$, proving (9).

Use as dominating transverse measure $\sum_{|x|\le M}|\sigma_{k,x}|$. At almost every $y$ the density of $\nu_k$ relative to this measure times circle Haar is a trigonometric polynomial. Integrate (9) to get
$$
 \|\nu_k\|\le 5\frac{1+r}{1-r}e^{10Mq}
                 \big(\rho_k(A^c)+\|\nu_k-\rho_k\|\big).
$$
For fixed $q,s$ take $2k$-th roots. By (7) and the tail estimate the left side has lower limit at least $h/3$. The upper limit on the right is at most $e^{60q/h}h/6<h/3$, since $e^{3/5}<2$. This contradiction supplies two points in the band whose momenta differ by $(q,0,0)$. Conjugate the second and apply Section 4. For $q=0$ use one point twice, and negative $q$ follows by conjugation. This proves (2).

If $0<m\le1$, $m$ occurs in the support by compactness. Use $s=m$ and split $q$ into $\max(1,\lceil100|q|/s\rceil)$ equal increments. Add the points from (2) to get the upper bound of (3). If $m=0$, simplicity excludes energy zero as an atom on the complement. Hence there are positive support energies $s\downarrow0$. Apply the same bound with $s$ and pass to the infimum. At $q=0$ addition to the conjugate gives $d(0)\le2m$ in either case. This proves all the spectral comparisons without assuming a mass gap.

## 7. Applying the bounds to Wilson phases

Here we justify use of the earlier slice trials in the selected components. It would be insufficient just to cite their result on ordinary hypercubes. We give the change in hypotheses explicitly.

**Deleting a crossing factor.** For any coordinate use the stationary temporal-gauge arrays of Zhang, obtained by aligning columns on the finite interval under consideration. Across the bond $0,1$ write $K_J(X,Y)=\exp(b\,X_J\cdot Y_J)$ with all real and imaginary entries included, for a finite link set $J$ of the slice. The bond form with the additional multiplier $1/K_J$ is positive. For adjacent-array tests $f$ take a finite set $I$ containing $J$ and their supports. In the bond case of Zhang's insertion lemma the denominator is $K_I$ and the numerator $K_{I\setminus J}\overline{f(X)}f(Y)$ is positive. Equivalently use real and imaginary parts and the skew assertion of that lemma. This adjacent version is all that the variational estimate below needs.

For the full form one can use Zhang's depth reduction with the following detail. At depths at least two the deleted factor stays among retained variables while integrating one layer inward from the deepest patch, so the uniform conditional approximation is unchanged. At depth one enlarge the integrated patch $I$ on each of the two adjacent layers to include $J$. In the conditional numerator the only crossing factor on this patch is now $K_{I\setminus J}$. Expand it uniformly in sums $u(X)u(Y)$ and keep the original conditional normalizer. For each term the two numerator integrations separate. Specifically the one-side integrand is $K_I(X,Z)H(X,\xi)u(X)f(X,Z,\xi)$, with $Z$ the outer patch, $\xi$ retained near variables and $H$ continuous and strictly positive. Its integral in $X$ is uniformly approximable by $\int K_I(X,Z)p(X,\xi)\,dX$ by polynomial density and invertibility on finite polynomial spaces, as in the cited proof. Replacing by $p/H$ on both sides now gives the adjacent form with all $K_I$ deleted. The conditional normalizer is bounded away from zero for each fixed patch. Taking first the approximation limit and then the expansion limit proves positivity.

For clarity this also permits [Yu's local injectivity argument, #4684, §2.2](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C5/proof.md) in the auxiliary array space. Slice multiplication $M_f$ has norm at most $\|f\|_\infty$ by site positivity applied with the factor $(\|f\|_\infty^2-|f|^2)^{1/2}$, and adjoint $M_{\bar f}$. With $r$ the entries on $J$, expand
$$
 \langle v,Tv\rangle=\sum_{\alpha}\frac{b^{|\alpha|}}{\alpha!}
              B_J(M_{r^\alpha}v,M_{r^\alpha}v),
$$
where $B_J$ is the deleted form. Its constant term bounds $B_J$ by the original form, and the factorials give norm convergence on the completion. If $Tv=0$ all terms vanish, hence the same holds after multiplying $v$ by any slice monomial. Thus $\ker T$ is orthogonal to every $M_f T u$ for slice polynomials $f$. Such products span a dense subspace by separating off the first slice of any array polynomial. The physical space embeds by evaluating gauge-invariant cylinders in the aligned arrays and is reducing for $T$. This excludes a zero transfer eigenvector, without asserting a strictly positive lower endpoint for the transfer spectrum. Compare [Fredenhagen (1985)](https://doi.org/10.1007/BF01210746).

**Short-time cost and large boxes.** Use [#6542, §1, equations (1)–(5) and the tube argument](https://github.com/DTitovAI/physics-commons-research/blob/cab7bcdb8c85c704eeadf6a2689cb2afc1875bc6/pc-141-ym-c12-transfer-intervals/1-trials.md) with the norm trial in both groups. Here are the inputs to that result and why each remains valid.

* In §1.1 the Gaussian smoothing inequality uses exactly the adjacent deleted form above and stationarity. In the deleted form integrate the test $e^{\sqrt b X\cdot z-b|X|^2/2}(G(z/\sqrt b-X)-f(X))$ against standard Gaussian $z$, with $f(X)=\mathbb E G(X+z/\sqrt b)$. The product restores $K_J$ and the conditional Gaussian has mean $\sqrt b(X+Y)$. The resulting inequality is $\mathbb E|f(X)-f(Y)|^2\le\mathbb E_X\operatorname{Var}_z G(X+z/\sqrt b)$, by bounding the common-noise covariance by the average variance.
* In §1.2 the lag inequality for open lines uses the auxiliary coordinate transfer in each relevant direction. The elementary rectangle bound $Cmn/b$ uses the single-link smoothing inequality in each orientation. In the path comparison the roles of the two directions can be chosen afresh for each rectangle. All estimates are uniform over the finite set of orientations, with no equality of expectations under axis exchange needed. Thus the two routing steps giving $C(m+n)/b$ apply.
* Sections 1.3–1.4 then use only those rectangle estimates, independent auxiliary noise, deterministic geometry and the conditional density in a finite tube. That density is the Wilson DLR density in the selected law. The norm trial requires no symmetry under charge conjugation. The two frequencies are tested in that law, allowing the chosen one to depend on the state.

Consequently at the largest dyadic $R\le\sqrt b$ for large $b$ there is a bounded physical time-zero $f$ with $\mathbb E\operatorname{Var}(f\mid S^c)\ge d_*>0$ on the tube of §1.4 and $\langle[f],(1-T)[f]\rangle\le K/R$. Its centered site norm squared equals its ordinary variance, at least $d_*$. Hence $1-e^{-m}\le K/(Rd_*)$ and $m\le C_N/\sqrt b$. The constants are uniform. No lower estimate on $m$ has entered.

**Two neighboring scales.** For a concrete cancellation test choose the preceding centered norm trials $v_1,v_2$ at dyadic $R,2R$ with $R\ge R_0$ and $2R\le\sqrt b$. Separate their bases by $64R$ along direction 2 and put $a=64R$. Write $v=c_1 v_1+c_2 v_2$ and $v'=(1-U_1^a)^2v$. All six trial boxes, including the corresponding tubes and one-link collars, are mutually separated. In ordinary probability space subtract from each centered trial its conditional mean given its tube exterior. These residuals have squared norm at least $d_*$ and are pairwise orthogonal, since the conditional mean only uses the rest of the trial and plaquettes meeting that tube. Each residual pairs with its own centered trial to give its squared norm and pairs to zero with all the others. Bessel's inequality and the time-zero norm identity give
$$
 \|v'\|^2\ge 6d_*(|c_1|^2+|c_2|^2),\qquad
 \|v\|^2\le2(|c_1|^2+|c_2|^2).
$$
The factor 6 is $1^2+2^2+1^2$. Section 3 now gives
$$
 \|(1-T)^{-2}v'\|^2\le \frac{256a^4}{3d_*}\|v'\|^2 .
$$
This includes subtraction after projecting the second filtered trial orthogonally to the first. The differences are needed in this argument. This is no uniform inverse-moment estimate on the full vacuum complement.

## 8. Consequences and comparison

* [#6542](https://github.com/OpenRSI-Foundation/physics-commons/issues/6542), [#7238](https://github.com/OpenRSI-Foundation/physics-commons/issues/7238) and [#8840](https://github.com/OpenRSI-Foundation/physics-commons/issues/8840) concern occupied intervals with momentum folded by a spatial grid. Compare also [#8985](https://github.com/OpenRSI-Foundation/physics-commons/issues/8985) for charge sectors. Here (1) excludes energies on the entire specified momentum region and (2) puts points over an interval on an original axis at every occupied positive scale. We do not infer density of a given trial or parity-resolved results from support. The state hypotheses differ.
* [#10063](https://github.com/OpenRSI-Foundation/physics-commons/issues/10063) used a first difference and conditional scalar susceptibility for a single plaquette. The powers in Section 3 work for arbitrary future vectors and need no scalar susceptibility. They use a diagonal inequality for all such tests in a specified law. We make no claim that the weaker plaquette input alone implies (1).
* There is a further **conditional** consequence. If one imports the exponential upper estimate stated in [#8211, §1(a)](https://github.com/OpenRSI-Foundation/physics-commons/issues/8211) in the same phase, then for $a=12\pi^2/(11N)$ and every fixed $0<\epsilon<a$ the comparison $d(q)\asymp |q|$ extends down to $|q|=\exp[-(a-\epsilon)b]$ for all sufficiently large $b$. Apply (3) with its bound on $m$ using $\epsilon/2$. For $|q_b|=\exp(-c b+o(b))$, $0<c<a$, the rate of $d(q_b)$ is then exactly $c$. This paper has not verified the construction behind that input. No part of (1)–(3) or the polynomial range depends on it.
* If the same state admits the diagonal reflection hypotheses with each spatial axis, (1) applies with the maximum over axes. Adding three axis points gives an upper bound $48m+1600\sum_i|p_i|$ on the full momentum edge for $m\le1$. Choosing three different states separately would not justify this statement.

At zero momentum the unknown scale is still $m$ up to a factor of two. In particular (3) is compatible with a massless theory. Selecting a pure state from tilted periodic limits does not settle the vacuum requirement for an ordinary direct limit in [YM-C5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C5/). [YM-C12](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C12/) and the continuum problem remain open.
