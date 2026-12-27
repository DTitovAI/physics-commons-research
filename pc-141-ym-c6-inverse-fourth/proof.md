# From the scalar Wilson susceptibility to an inverse fourth moment for one plaquette

PC-141 · YM-C6 · Partial result

## 1. Statement and inputs

Use isotropic defining-action SU(2) Wilson theory on the four-dimensional unit lattice. A plaquette of type $p=ij$ is anchored at its low corner $x$. Write $P_p(x)=\tfrac12\operatorname{Tr}U_{p,x}$ and use product link Haar measure with weight $\exp(\beta\sum P)$, one copy of each unoriented square, $\beta=\beta_W=2b>0$. At **fixed** coupling take a direct local limit of periodic rectangular boxes with all periods tending to infinity. Center every variable in that law. Set
$$
 c_{i,p}(t)=\operatorname{Cov}(P_p(0),P_p(te_i)),\qquad
 v=\max_p\operatorname{Var}(P_p(0)).
$$
The target uses $i\notin p$. We shall use the other directions as well. Write $B_p(x)$ for the average of the four parallel $p$ faces of the unit four-cell at $x$. With $j,k$ the two missing indices these faces start at $x+u e_j+w e_k$, $u,w\in\{0,1\}$. Let $D(x)=\sum_p B_p(x)$. Use two inputs.

* **S (scalar).** For every finitely supported complex array $f$,
  $$
  \operatorname{Var}\Big(\sum_x f(x)D(x)\Big)\le H\sum_x|f(x)|^2. \tag{1}
  $$
  Variance uses absolute squares. Section 2 supplies this input in a selection of periodic limits at almost every coupling.
* **R (diagonal).** For the reflections across $x_i\pm x_j=m$ for every distinct pair and integer $m$, require reflection invariance of plaquette first and second moments and reflection positivity on linear combinations of centered plaquettes supported in a closed half-space. Support includes the full square. In formulas $\mathbb E\overline{(\theta F)}F\ge0$, with $\theta$ acting on geometry. Section 3 gives a sufficient condition on thermodynamic limits. This is an additional hypothesis.

**Theorem.** Under S and R, each of the six centered plaquette fields satisfies (1) with a numerical constant times $H+v$ in place of $H$. Moreover
$$
 \boxed{\displaystyle
 \sum_{t=1}^{\infty} t^3\max_{i,p} c_{i,p}(t)\le K(H+v).} \tag{2}
$$
All $c_{i,p}(t)$ are nonnegative for $t\ge1$. Here and below $K$ denotes finite numerical constants which may change. For a spatial face, $C_b(t)=o(t^{-4})$. Its positive transfer measure has no stationary atom and
$$
 \int_{[0,1]}(1-\lambda)^{-4}\,d\nu_P(\lambda)\le K(H+v).
 \tag{3}
$$
In particular its weight at $0\le -\log\lambda\le E$ is $o(E^4)$ as $E\downarrow0$. The bound applies to the limit itself. Almost every translation-ergodic component also has finite series and inverse moment for the spatial face, with the bound on average.

For example, outside a Lebesgue-null set of couplings, **if the infinite-volume Wilson Gibbs state is unique**, the conclusions hold in that state. More generally it suffices outside that same null set that plaquette first and second moments along the prescribed ordinary sequence converge and agree with those along suitably tilted subsequences as specified below. No weak-coupling uniqueness, no diagonal positivity for arbitrary direct limits and no positive mass are asserted. Section 7 proves sharpness within a larger class of fields.

The issue is cancellation. The scalar variance involves all thirty off-diagonal ordered pairs of different face orientations as well as the six individual terms. We first control this cancellation, then estimate transverse differences by temporal differences, then sum a frequency loss over all scales.

## 2. Axial facts and the scalar input

Here are the finite-volume details used below. Choose any coordinate $i$ as time of period $L$ and any transverse momentum $q$. Form a centered Fourier sum over one layer, normalized by the square root of the number of transverse sites. Use a single $P_p$ or any linear combination of the six $B_p$. Its autocovariance $a_h$ with the layer $h$ steps away is real and satisfies $a_h=a_{L-h}$. This follows by reflection through the midplane of the original layer (through the site for a raw spatial face), also for complex sums. Translation invariance gives $|a_h|\le a_0$.

For $1\le h\le L-1$, $a_h$ is a positive mixture of
$$
 \lambda^{h-1}+\lambda^{L-h-1},\qquad 0\le\lambda\le1, \tag{4}
$$
with $0^0=1$. In particular $a_h$ is nonnegative and decreases to the midpoint. To see this, use the spatial transfer kernel $V K V$ where $V$ is the exponential of half the spatial action in the weight and $K(X,Y)=\prod_e\exp(\beta X_e\cdot Y_e)$ in unit quaternions. Integrating time links is the spatial vertex-gauge projection on this kernel. Indeed a layer gauge change makes its time links identities and changes the upper spatial array by those vertex gauges. The projection commutes with the kernel by simultaneous invariance. Positivity follows from the exponential series in real inner products. Denote the projected transfer by $T$. Its continuous bounded kernel is Hilbert–Schmidt.

A linear insertion symmetric under reflected layer reversal gives a marked kernel $A$ by integrating the same layer with the centered observable included. Reversing endpoints and inverting the time links gives the adjoint for the conjugate observable. The four-face average is symmetric even when some terms lie on the two end slices. A raw face crossing the layer is also symmetric. The layer formula is
$$
 a_h=\operatorname{Tr}(A^*T^{h-1}AT^{L-h-1})/\operatorname{Tr}(T^L).
$$
For a spatial face the formula uses multiplication $M$ and powers $h,L-h$ instead. This follows by integrating successive layers, including shared slices just once. The sum over eigenvalue pairs has nonnegative squared coefficients. Symmetrize in $h,L-h$ and factor out the larger eigenvalue to obtain (4), with its ratio parameter. Both eigenvalues zero give no term for $L\ge4$. At zero separation use the actual variance. Reflection across a coordinate site plane also gives the ordinary positive half-space form, by conditioning on the shared slices for even periods or using the positive opposite cut for odd periods. For the latter cut one integrates the crossing time links in the same projected kernel. These statements pass to the infinite-volume local limit.

The discrete full Fourier variance at frequency $r$ in direction $i$ equals $a_0+\sum_{h=1}^{L-1}a_h\cos(rh)$. Its maximum is at zero. In fact it decreases for grid frequencies $0\le r\le\pi$. For a summand (4) the difference between $r<r'$ is
$$
 \frac{2(1-\lambda^L)(1-\lambda^2)(\cos r-\cos r')}
 {D_r D_{r'}},\qquad D_r=(1-\lambda)^2+2\lambda(1-\cos r). \tag{5}
$$
This is a geometric sum for $\lambda<1$. At $\lambda=1$ the only excess is at zero frequency. The same facts hold in every coordinate independently. Thus the scalar field $D$ on the torus obeys (1) by Parseval with
$$
 H_\Lambda=|\Lambda|^{-1}\operatorname{Var}_\Lambda(\sum_{x,p}P_p(x))
 =\partial_\beta^2\big(|\Lambda|^{-1}\log Z_\Lambda\big).
$$
At zero frequency the averaging leaves the total unchanged.

For any limit along a sequence with finite $\liminf H_\Lambda$, pass to a subsequence realizing that liminf to obtain S. For any **predetermined** sequence of boxes, $\int_I H_\Lambda\,d\beta\le12$ on every interval $I$ since the first derivative lies in $[-6,6]$. Fatou gives finite liminf at almost every coupling. Compactness then gives a direct limit satisfying S along a further subsequence. If the moments converge along the entire prescribed sequence the same conclusion holds for those moments. This argument does not bound arbitrary subsequences selected separately at each coupling.

Even without R there is a scalar consequence. For the selected limit the covariance of $D$ on any axis is nonnegative at positive lags and its sum over that axis including lag zero is at most $H$, by applying (1) to normalized long segments and taking the limit. In particular it is $o(t^{-1})$ by monotonicity.

## 3. A sufficient condition for R

We use the diagonal periods of [Jinbo Zhang, #4243, “Diagonal cuts and a choice of infinite-volume states”](https://github.com/powerofjinbo/wilson-perimeter/blob/38a7c57fc115c9e8701e7adc8912a5fde8c98c05/submission/wilson_perimeter.tex). Compare also the free-cube cut in [#6570](https://github.com/DTitovAI/physics-commons-research/blob/4f8ba07db058fecd6315778267deb988b3553b42/pc-141-ym-c9-central-plaquette/1-cuts.md). We include the geometry to specify exactly which limit comparison would suffice.

For the cut $x_i-x_j=0$, use the torus with period vectors
$$
 L(e_i-e_j),\quad L(e_i+e_j),\quad Le_k,\quad Le_l
$$
where $k,l$ are the other directions. The height $x_i-x_j$ now has period $2L$. Swapping $i,j$ fixes both seams pointwise, since at height $L$ its displacement is a period vector. Fix the links within these seams. No link jumps over a seam. The only plaquettes straddling one are of type $ij$. Their two paths from one seam vertex to the opposite vertex are reflections, with common endpoints. The weight is $\exp(\beta U\cdot V)$ for the two path quaternions. Its series is a sum of reflected products with positive coefficients. All other factors on the two sides are reflected copies or seam factors. Integrating gives a nonnegative form by squares. Sign changes and translations give the remaining cuts.

Consequently R follows if, for each required pair, tilted periodic limits reproduce the given plaquette one- and two-point data (one can also use sign symmetry of the ordinary limit). For an ordinary **hypercubic** limit it is enough to match a single tilted pair, by signed permutation symmetry of the ordinary data. Equivalently it suffices to match the means and connected covariances of all translated face types in this comparison. No joint convergence of all observables is required. In particular uniqueness of the Gibbs law suffices since every such local limit obeys Gibbs resampling by continuity of the finite kernels. On the ordinary even cubic torus the opposite seam at height $L/2$ is moved by the swap. We do not assume the same finite-volume proof there.

## 4. Controlling orientation differences

Use normalized Haar measure on the frequency torus $[-\pi,\pi]^4$. The Fourier transforms of covariance kernels are positive measures (positive matrices for several observables), by the spectral theorem for lattice translations. For $a>0$ multiply the covariances at displacement $x$ by $\exp(-a|x|^2)$ before taking Fourier transforms. This convolves their measures with the product of circle heat kernels of time $a$. Denote the resulting continuous matrix for $B$ by $Q_a$ and the raw face densities by $S_{p,a}$.

Setting one frequency component to zero increases $Q_a$ in quadratic form order, and likewise for $S_{p,a}$. Indeed the Fourier coefficients in that coordinate after smoothing in the others are nonnegative by the axial layer formula. More explicitly, for each fixed separation their transverse measures are weak limits of the normalized nonnegative discrete transverse spectra $a_h(q)$, since their Fourier coefficients converge. Gaussian damping in the remaining coordinate preserves positivity of those coefficients. Reflection in any coordinate preserves $Q_a$ under the corresponding frequency sign flip because all cell anchors shift by the same amount upon reflection. The raw single-face densities are separately even as well.

Put $J_a=\sum_p S_{p,a}(0)$, $u=\mathbf1/\sqrt6$. We have $u^*Q_a(0)u\le H/6$ by (1). The unsmoothed diagonal measure for $B_p$ is the raw measure multiplied by $\prod_{j\notin p}\cos^2(k_j/2)$. Two consequences, for $0<a\le1$, are
$$
 \operatorname{tr} Q_a(0)\ge(1-Ka)J_a,\qquad
 (Q_a)_{pp}(k)\le(2\sin^2(s/2)+Ka)S_{p,a}(0)
 \quad\text{if } k_j=\pi\pm s\pmod{2\pi},\ j\notin p. \tag{6}
$$
Indeed for the circle heat kernel $g_a$ one has $\sin^2(z/2)g_a(z)\le K a g_{2a}(z)$ by the periodized Gaussian formula. Widening one convolution by another time $a$ keeps the result below the old supremum. Use $1-\prod(1-b_j)\le\sum b_j$ and $\sin^2((s+z)/2)\le2\sin^2(s/2)+2\sin^2(z/2)$.

Fix $0<s<1/10$ to be chosen small. Write $K_A=s\sum_{i\in A}e_i$ for a subset of the four axes, $L_A=Q_a(0)-Q_a(K_A)$. The matrices $L_A$ are positive semidefinite and increase with inclusion. Fix $i\in A$, $j\ne i$, $k\notin\{i,j\}$, and let $w$ be the difference of orientation basis vectors for $ik,jk$. Set $D_0=A\setminus\{i,j\}$ and
$$
 F(z)=w^*Q_a(K_{D_0}+z(e_i-e_j))w.
$$
We claim
$$
 F(0)+F(\pi)\le F(s)+F(s+\pi). \tag{7}
$$
In fact every nonconstant **even-indexed** Fourier coefficient of $F$ is nonpositive. To check the index $2h$, $h\ge1$, restrict the field $B_{ik}-B_{jk}$ to cells anchored on $x_i-x_j=h$. Their full supports lie on the positive side, since the height range is $[h-1,h+1]$. Under the swap the field changes sign. By R, the covariance between these anchors and their reflected anchors, indexed using the same tangential translations, is a negative semidefinite kernel. The reflected anchor of $h e_i$ is $h e_j$. The displacements in question are exactly
$$
 h(e_i-e_j)+y,\qquad y_i=y_j.
$$
The Gaussian factor splits as $e^{-2ah^2}e^{-a|y|^2}$. Multiplying the tangential kernel by the latter positive definite function preserves the sign, and its absolutely convergent Fourier sum at $K_{D_0}$ is nonpositive (test on normalized increasing boxes in the tangential lattice). This is the coefficient claimed, with the negative indices given by conjugation. Adding the translate by $\pi$ keeps only the even indices, proving (7).

By separate sign symmetry, $F(s)$ uses $K_{D_0\cup\{i,j\}}$. Each component in $F(s+\pi)$ misses one of $i,j$. Use (6), matrix positivity and $F(\pi)\ge0$ in (7) to obtain
$$
 w^*L_Aw\le w^* L_{D_0}w+
 (4\sin^2(s/2)+Ka)(S_{ik,a}(0)+S_{jk,a}(0)). \tag{8}
$$
For fixed $i$ the six possible differences $w$ are the edges of a cycle on six vertices. Indeed the three orientations containing $i$ and the other three form a bipartition with one perfect matching removed. The sum of $ww^*$ has eigenvalues $0,1,1,3,3,4$ and kernel spanned by $u$. Thus for any positive matrix $L$,
$$
 \operatorname{tr}_{u^\perp}L\le\sum_w w^*Lw,\qquad
 w^*Lw\le2\operatorname{tr}_{u^\perp}L.
$$
Put $M_r=\max_{|A|=r}\operatorname{tr}_{u^\perp}L_A$. Each vertex occurs twice, so with $E_a=(8\sin^2(s/2)+Ka)J_a$ we get
$$
 M_1\le E_a,\qquad M_2\le12 M_1+E_a,\qquad
 M_4\le12M_2+E_a\le157 E_a.
$$
For the last inequality $D_0$ always has size two.

At $K_{\{1,2,3,4\}}$ all diagonal entries are at most $K_s v$ uniformly in $a$. For a raw face the smoothed coefficients in one direction at fixed transverse momentum are nonnegative and decreasing for $h\ge1$, bounded by the coefficient at zero. This follows from (4) first for fixed $h$ on large boxes and then by transverse convolution and the limit. Summation by parts gives the value at $s$ at most $(1+2/\sin(s/2))$ times that zero coefficient, which is the average over the frequency in this direction. Iterate for all four coordinates. A cell diagonal is bounded by the raw one by the multiplier formula.

Combining gives
$$
 (1-Ka)J_a\le H/6+157 E_a+6 K_s v.
$$
Fix, for instance, $s=1/64$ so $157\cdot8\sin^2(s/2)<1/4$, then take $a$ sufficiently small. Thus $J_a\le K(H+v)$. Since each $S_{p,a}$ is maximized at zero and heat smoothing is an approximate identity, every raw spectral measure has density bounded by $U=K(H+v)$. This proves the single-face version of (1). No value at a point of a possibly discontinuous limiting density has been used.

## 5. Transverse differences

Write $X_p=P_p-\mathbb E P_p$, $\Delta_j=\tau_{e_j}-1$, and define
$$
 c(t)=\max_{i,p} c_{i,p}(t),\qquad
 d(t)=\max_{i,p,j\ne i}\mathbb E[(\Delta_j X_p)(0)(\Delta_j X_p)(te_i)] .
$$
All entries are nonnegative and decreasing for $t\ge1$ by Section 2, also for a transverse difference because its momentum multiplier is an absolute square. They are bounded by $v$ and $4v$ respectively. For $t\ge1$ each undifferenced entry is a positive mixture of $\lambda^{t-1}$ on $[0,1]$. This follows from (4) by weak compactness of the weights, bounded by the lag-one value. In the backwards term $\lambda^{L-h-1}$ the difference from $\lambda^{L-2}$ tends to zero uniformly in $\lambda$ for fixed $h$, so any surviving constant can be put at $1$.

We claim, for dyadic $t\ge128$,
$$
 d(t)\le \frac{K}{t}\sqrt{d(t/8)c(t/8)}. \tag{9}
$$
Fix a term and write $t=2n$, $F=\Delta_j X_p$, $G=\tau_{te_i} F$. The plane $x_i+x_j=n$ separates the two supports. Cauchy–Schwarz for R gives
$$
 |\mathbb E FG|^2\le (\mathbb E F\theta F)(\mathbb E G\theta G).
$$
In each factor one difference is transverse and the reflected one is a time difference of a possibly different face. Their transverse positions need not agree.

Here are coordinates for the second cut. If $z$ is the center of the difference (plaquette center plus $e_j/2$), its reflection has $i$-coordinate $n-z_j$. For $F$ and $G$ the time-center separations from their reflections therefore lie between $n-2$ and $n+2$. Put an axial site plane at the nearest integer to the time midpoint in each factor. The two supports are separated because each extends by at most one time unit from its center. Axial reflection Cauchy–Schwarz bounds the factor by the product of the two reflection norms. For each square of a norm the distance $h$ between a center and its axial reflection is an integer in $[n-3,n+3]$.

The transverse squared norm is at most $d(t/8)$. For the time difference of type $p'$ it equals
$$
 c_{i,p'}(h-1)-2c_{i,p'}(h)+c_{i,p'}(h+1).
$$
Indeed the closer endpoints of the two differences have the same sign, and the more distant endpoints also have the same sign. The mixture representation bounds this by $Kt^{-2}c(t/8)$ since
$(1-\lambda)^2\lambda^{h-2}\le Kt^{-2}\lambda^{t/8-1}$ throughout this range. These two bounds in each factor give (9).

For the dyadic sums up to any $N$, write
$$
 X_N=\sum_{t=1,2,4,\ldots\le N} t^4 c(t),\qquad
 Y_N=\sum_{t=1,2,4,\ldots\le N} t^6 d(t).
$$
Cauchy–Schwarz in (9), with the finite initial range bounded directly, yields
$$
 Y_N\le Kv+K\sqrt{Y_N X_N},\qquad Y_N\le K(v+X_N). \tag{10}
$$

## 6. Summing without a logarithmic loss

Fix $i,p$. Write $S(r,q)$ for the raw bounded spectral density with axial frequency $r$ and three transverse frequencies $q$. Let $A_h(q)$ be its $h$-th Fourier coefficient in $r$. All integrations use normalized frequency measure unless a rescaled Euclidean variable is specified.

For almost all $q$, $A_h(q)$ for $h\ge1$ is a positive mixture of $\lambda^{h-1}$. To see this, in finite volume put the forward weights of (4) at $(q,\lambda)$ and the backward lag-one contributions at $(q,1)$, giving transverse grid points equal normalized counting weight before multiplication by the spectral weights. Total mass is at most $v$. Take a weak limit and use the uniform fixed-lag observation of Section 5. The marginal at lag one has density $A_1$ by convergence of every transverse Fourier coefficient. Disintegration gives the positive measures $d\mu_q(\lambda)$ simultaneously for all $h\ge1$. Also $A_0(q)\ge0$.

For almost every such $q$, $A_0+2\sum_{h\ge1} A_h\le U$, by taking the Poisson integral at frequency zero and increasing its radius to one. In particular $A_h$ decreases with $h\ge1$ and $h A_h\le U$. Thus the Fourier series is absolutely summable, with a continuous version in $r$, and $\mu_q$ has no atom at $1$. For $0<r<r'\le\pi$,
$$
 S(r,q)-S(r',q)=
 \int \frac{2(1-\lambda^2)(\cos r-\cos r')}{D_r D_{r'}}\,d\mu_q(\lambda).
 \tag{11}
$$
This follows by summing the geometric series for positive lags, including the limit at $\lambda=0$. In particular the density is decreasing in absolute frequency separately in each coordinate, in the almost-everywhere slice sense. Comparisons at scaled arguments below hold almost everywhere by Fubini and nonsingular coordinate dilations.

For $t\ge4$ and $1/t\le r\le2/t$ we have
$$
 t(A_t(q)-A_{2t}(q))\le K(S(r,q)-S(2r,q)). \tag{12}
$$
Indeed with $z=t(1-\lambda)$ the integrand on the left is
$t\lambda^{t-1}(1-\lambda^t)\le t^2(1-\lambda)e^{-z/2}$.
The one on the right is at least a numerical constant times $t^2(1-\lambda)/(1+z^2)^2$, by $\cos r-\cos(2r)\ge c r^2$ and $D_{2r}\le (1-\lambda)^2+4r^2$. This proves (12) uniformly even for arbitrarily small energies.

Take $R\ge1$ fixed for the moment. For dyadic $t\ge4R$ split $c_{i,p}(t)-c_{i,p}(2t)$ into two integrals of $A_t-A_{2t}$. On $|q|_\infty>R/t$ it is at most $K t^2 d(t)/R^2$ by multiplying $A_t$ by $\sum_{j\ne i}4\sin^2(q_j/2)$ and integrating. On the inner box use (12) with $r=x/t$, averaged over $1\le x\le2$, and put $q=y/t$. The inner contribution multiplied by $t^4$ is at most
$$
 K\int_1^2 dx\int_{[-R,R]^3}dy\,
 \left[S(x/t,y/t)-S(2x/t,2y/t)\right].
$$
Here we decreased the subtracted term by doubling all transverse coordinates too. The dyadic sum telescopes at each fixed rescaled frequency, giving at most $K R^3 U$ after integration. This use of a loss, instead of a bound on $A_t$ alone, is what makes the endpoint sum finite.

For a maximizing entry of $c(t)$, subtracting $c(2t)$ only decreases its difference. Sum the inner bounds over the finitely many entries. The high-frequency estimate has a numerical coefficient independent of $R$. For $X_N$ we obtain
$$
 X_N\le K_R(v+U)+\tfrac1{16}X_N+K R^{-2}Y_N .
$$
Indeed for $2t\le N$ the $c(2t)$ terms have weight $1/16$ after reindexing. For the last dyadic time $t$ use $t A_t(q)\le U$ on the inner box and the same transverse estimate on the outside, now without subtraction. The initial range costs at most $K_R v$. Choose $R$ large enough in (10) to absorb the last term. All bounds are uniform in $N$. Monotonicity on $[t,2t)$ now proves (2) and $t^4 c(t)\to0$.

For a spatial plaquette the transfer moments start at lag zero, with $c_{i,p}(t)=\int\lambda^t d\nu_P$ by the slice construction (or the corresponding limit of the spatial multiplication formula in Section 2). The identity $\sum_{t\ge1} t^3\lambda^t=\lambda(1+4\lambda+\lambda^2)/(1-\lambda)^4$ and the variance bound give (3). Restricting the integrable inverse power to $[e^{-E},1]$ proves the small-energy assertion.

To see the component statement, the variance of a length-$n$ time average of the centered spatial face tends to zero by (2). By conditional Jensen the component means thus coincide almost surely. Almost every translation component of a periodic limit has the positive time representation, as shown in [Yu, Section 2](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C6/proof.md) and [He, Section 6](https://raw.githubusercontent.com/Greyyy-HJC/PC-141-C5/36625635d8dd14b231e016438201739abb375f28/README.md). Equivalently, coordinate reflection invariance of the component laws lets one localize both axial reflection inequalities by invariant weights approximated by distant half-space functions, as in those proofs. The total covariance formula and Tonelli give the stated averaged bounds. The components need not themselves be direct periodic limits.

## 7. Two tests outside Wilson theory

### 7.1. Sharpness even with both inputs

The powers in (2)–(3) cannot be increased using just the two inputs and the axial covariance properties used above. Consider a centered real stationary Gaussian **site** field $Z$ with density
$$
 f(k)=\sum_{n\ge1}\frac1{n^2}
 \frac{m_n^2}{m_n^2+4\sum_{i=1}^4\sin^2(k_i/2)},\qquad m_n=2^{-n}.
$$
Its variance $\sigma^2$ and spectral supremum are finite. Take $Y=\sin Z$ and for each face take the average of $Y$ at its four vertices. These bounded variables have all required geometric symmetries.

For clarity, truncated sums are obtained from independent nearest-neighbor massive Gaussian fields by linear combination. On ordinary boxes they have coordinate site and bond reflection positivity. For sites condition on the seams, and for bonds expand the crossing weights $e^{cuv}$, $c>0$, in powers (absolute integrability follows also with $|uv|$ by the positive mass). On the tilted boxes of Section 3 conditioning on the seams suffices. The limiting covariances are the same Fourier integrals by Riemann sums, hence the linear diagonal inequalities hold. Truncation can then be removed in finite-dimensional laws. Axial covariance facts may also be seen from the Gaussian transfer kernel, a positive compact operator with the same layer symmetries as in Section 2. A face uses at most two adjacent slices and is reflection symmetric. For a spatial face the transfer starts at lag zero.

The site covariance of $Y$ equals $e^{-\sigma^2}\sinh(\mathbb E Z_0 Z_x)$. Its Fourier density is bounded, since the $j$-fold convolution of $f$ has supremum at most $\|f\|_\infty(\sigma^2)^{j-1}$. Thus S holds for the averaged faces. The covariance of $Z$ is nonnegative everywhere by the massive lattice Green function expansion in nearest-neighbor walks. The site covariance of $Y$ therefore dominates $e^{-\sigma^2}\mathbb E Z_0 Z_x$.

At $t=2^n$, keep just mass $m=m_n$ in the site covariance on the axis. The time Fourier coefficient of its resolvent at transverse frequency $q$ is $e^{-t\omega}/(2\sinh\omega)$, where
$$
 2(\cosh\omega-1)=m^2+4\sum_j\sin^2(q_j/2).
$$
This follows by the one-dimensional geometric series. On $|q|_\infty\le m$, $\omega$ is comparable to $m$. The transverse volume is of order $m^3$ and the numerator of the corresponding term in $f$ is $m^2/n^2$. Retaining same-vertex pairs in a spatial face thus gives
$$
 c_{i,p}(2^n)\ge c_0\,2^{-4n}/n^2
$$
for some fixed $c_0>0$. By monotonicity the time series with weight $t^{3+\epsilon}$ diverges for every $\epsilon>0$, and the mass is zero. This example tests the implication from the covariance assumptions. It uses no Wilson law and says nothing against a positive Wilson mass.

### 7.2. Scalar cancellation if diagonal positivity is dropped

In the same construction replace $f$ by the massless density
$[4\sum_i\sin^2(k_i/2)]^{-1}$, integrable in dimension four. The reflection facts for the site field follow by taking the mass down to zero after the volume limit. Multiply each of the six face averages by a sign for that orientation, chosen once for the whole lattice by permuting three plus signs and three minus signs uniformly and independently of the Gaussian field. This preserves signed coordinate permutation symmetry in law. Coordinate reflections preserve each face type, so the axial properties persist. Every $B_p$ is now the same average over sixteen vertices times its sign. Hence $D=0$ identically. Nevertheless the single-face axial correlation is bounded below by a positive constant times $t^{-2}$ for large $t$, by the same resolvent calculation restricted to $1/t\le |q|_\infty\le 2/t$. It tends to zero by integrability and the sine covariance formula.

For $B_{ik}-B_{jk}$ the diagonal reflection through $x_i=x_j$ reverses the orientation difference, while the expected squared sign difference is strictly positive and the site covariances are strictly positive at every separation. The reflected form is strictly negative for a cell on the positive side. Thus even exact scalar cancellation and axial positivity with vanishing face correlations do not imply (2). Both examples concern abstract fields.

## 8. Relation to the target

[YM-C6](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C6/) concerns the large-time rate at fixed coupling, then the weak-coupling limit. Compare [Chatterjee, Problem 5.1](https://arxiv.org/pdf/1803.01950#page=9). My [earlier window, #6489](https://github.com/OpenRSI-Foundation/physics-commons/issues/6489) and the larger single-face window of [Kim, #9093](https://github.com/OpenRSI-Foundation/physics-commons/issues/9093) give upper bounds on mass via correlation lower bounds. [Ge, #8375](https://github.com/OpenRSI-Foundation/physics-commons/issues/8375) gives an exponential lower bound on correlations along a coupling sequence. [He, #7939](https://github.com/OpenRSI-Foundation/physics-commons/issues/7939) removes the stationary contribution after component selection. The new direction here is an all-time **upper** control on correlations under S and R, including a summable endpoint and two limitation examples. This argument uses no weak-coupling expansion. Axial site monotonicity in reflection-positive models has a broad literature, for example [Lees and Taggi](https://arxiv.org/abs/2002.12666). The specific orientation, derivative and summation arguments are given above.
