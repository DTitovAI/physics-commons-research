# Two propagating channels below the second homogeneous cutoff

**PC-1093 · Denis Titov (DTitovAI)**

## 1. Statement and conventions

Consider [PC-1093](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1093) and the maximum-mode conjecture in [Miller, Eq. (3) in the supplement](https://arxiv.org/pdf/2209.03552) and the [Roadmap on Nonlocality](https://arxiv.org/html/2503.00519v1). We give a single-frequency result for a lossless strip, using its **actual propagating modes** for the ports. The transverse confinement is Dirichlet for both devices. A propagating Bloch mode here has a unit-modulus multiplier, nonzero longitudinal power and no decay over arbitrarily many cells. Only such modes are launched and received. No tunnelling between nearby source and detector planes is used.

**Result.** There is an explicit reciprocal scalar index profile bounded by 2 in a strip of width $\pi$ with at least two flux-orthogonal right-going and two left-going propagating modes at a frequency where the uniform index-2 reference has only one per direction. On matched modal ports a segment of any integer number of periods transmits two independent amplitudes in each direction with singular values 1 and 1. The rank excess exists already **per direction**. The two-direction count is four versus two for the corresponding scattering ports.

There is an important distinction concerning the near-field exclusion. A real Bloch wave may have closed transverse harmonics in a slice analysis. The result above concerns transmission by extended modes of the actual material. If one requires that no coherent input transport positive net power in the closed sector of a *frozen transverse cut*, the comparison instead follows from a flux inequality, proved in Section 6. We explicitly test the example against that stronger convention. We make no claim of a free-space pixel coupler or of a device satisfying both conventions simultaneously.

## 2. Index profile and the mechanism

Take the electric field perpendicular to the $(x,y)$ plane with time dependence $e^{-i\omega t}$. The walls $y=0,\pi$ impose the same homogeneous Dirichlet condition in both guides. The scalar equation for the electric field is $(-\partial_x^2-\partial_y^2)\psi=k_0^2 n^2\psi$ with unit relative permeability. Set

$$
w=10^{-6},\quad E=4-w^3/6,\quad k_0=\sqrt E/2,\quad
G=\sqrt{E-1-7w/32},\quad P=2\pi/G .
$$

Thus $\lambda_0=2\pi/k_0$. Common rescaling of all lengths allows another choice of wavelength. Set

$$
V(x,y)=\frac{\pi}{8}(1+\cos Gx)\,{\bf1}_{0<y-\pi/2<w},
\qquad n(x,y)^2=4\left(1-\frac{V(x,y)}E\right).
$$

We have $0\le V\le\pi/4<E$, so the device is a positive scalar dielectric without gain, anisotropy, or nonreciprocity. The walls are the fixed transverse confinement, external to this index design. Nothing can pass around the cut. In the reference strip the real longitudinal wave numbers satisfy $\beta_j^2=E-j^2$ for integers $j\ge1$, so only $j=1$ propagates. The detuning from the second cutoff is small but **strictly positive** in $4-E$. It should not be computed by subtracting two rounded double-precision numbers.

In the periodic guide use $\theta=Gx$ and write $\psi=e^{ikx}f(\theta,y)$ with $2\pi$-periodic $f$. The pencil is

$$
H(k)=(G(-i\partial_\theta)+k)^2-\partial_y^2+V-E .
$$

Use the orthonormal basis $|m,j\rangle=e^{im\theta}\sqrt{2/\pi}\sin(jy)$ with normalized longitudinal measure $d\theta/(2\pi)$. Write $\mathcal P$ for the projection onto

$$
e_1=(|1,1\rangle+|-1,1\rangle)/\sqrt2,\quad
e_2=(|1,1\rangle-|-1,1\rangle)/\sqrt2,\quad e_3=|0,2\rangle ,
$$

and $\mathcal Q=I-\mathcal P$. The layer is next to a node of transverse mode 2. It shifts mode 1 by order $w$, mode 2 by order $w^3$, and couples them at order $w^2$. The last effect enters quadratically divided by the small detuning, so it can change the order-$w$ sign for just one standing combination.

## 3. Exact reduction with a uniform bound on all omitted modes

All estimates below also work for $0<w\le10^{-6}$. Put $D=\mathcal Q H(0)|_{V=0}\mathcal Q$ on the complement. Its diagonal is $m^2G^2+j^2-E$. On the complement its absolute value is at least 2, at least $j^2/2$ and at least $|m|G$. To check this, separate $m=0$ (exclude $j=2$), $|m|=1$ (exclude $j=1$) and $|m|\ge2$, and use $2.99<G^2<3$.

For a transverse function vanishing at the walls, $\|v\|_\infty^2\le\pi\|\partial_y v\|_2^2$ by integration. The layer estimate and the bound on $D$ give

$$
\left\||D|^{-1/2}\mathcal Q V\mathcal Q |D|^{-1/2}\right\|
\le \pi^2 w/2<5w .
$$

For complex $|k|\le w$, the other change in the sandwiched operator has norm at most $2|k|+|k|^2/2$. Consequently the sandwiched $\mathcal Q H(k)\mathcal Q$ differs from $\operatorname{sign}D$ by at most $8w$. Its inverse exists analytically and has norm at most 2. This is an inverse between the associated form spaces, or follows by the bounded Neumann series between $|D|^{-1/2}$ factors. In particular the single negative off-resonant mode is included.

Use the exact Schur complement
$$
S(k)=\mathcal P H(k)\mathcal P-
\mathcal P V\mathcal Q(\mathcal Q H(k)\mathcal Q)^{-1}\mathcal Q V\mathcal P .
$$
Write $v_i=\langle e_i,V e_i\rangle$. By the previous estimate
$\||D|^{-1/2}\mathcal Q V e_i\|^2\le5w v_i$,
using the operator norm of $|D|^{-1/2}\mathcal Q V^{1/2}$. Thus **each** entry of the subtracted term is bounded in modulus by $10w\sqrt{v_i v_j}$. We have $v_1=v_2\le w/4$ and $v_3\le w^3/3$.

The direct three-mode matrix is exactly
$$
\begin{pmatrix}
a&2Gk&c\\
2Gk&a&0\\
c&0&b
\end{pmatrix},
\quad
\begin{aligned}
a&=k^2-7w/32+\tfrac14\int_0^w\cos^2 s\,ds,\\
b&=k^2+w^3/6+\tfrac14\int_0^w\sin^2(2s)\,ds,\\
c&=-\tfrac{1}{4\sqrt2}\int_0^w\cos s\sin(2s)\,ds .
\end{aligned}
$$
In particular, with $d_0=1/32$ and $c_0=1/(4\sqrt2)$,
$$
|a-k^2-d_0w|\le w^3/12,\quad
|b-k^2-w^3/2|\le w^5,\quad |c+c_0w^2|\le w^4 .
$$
For example, use $|\sin z-z|\le |z|^3/6$ and $|1-\cos z|\le z^2/2$ for the real integration variable. The effective matrix is real symmetric for real $k$, since the cosine modulation has real Fourier coefficients. It has Schwarz reflection for complex $k$.

## 4. Two simple crossings

The rescalings below are congruences, multiplying on both sides by the displayed real diagonal. The contour test used twice is elementary. If $\|L^{-1}(S_{\rm scaled}-L)\|_\infty<1$ on the contour for the maximum absolute row sum norm, the straight-line interpolation of the two matrices is nonsingular there. By the argument principle their determinants have the same number of interior zeros with multiplicity. A single zero in a disk symmetric about the real axis is then real and simple. For real endpoints the same interpolation preserves inertia.

### Inner crossing

Put $k=w^{3/2}x$, $x_* =1/\sqrt2$ and take $|x-x_*|\le x_*/2$. Scale by $\operatorname{diag}(w^{-1/2},w^{-1/2},w^{-3/2})$. Compare with
$$
L_i(x)=\begin{pmatrix}
d_0&0&-c_0\\0&d_0&0\\-c_0&0&1/2+x^2
\end{pmatrix}.
$$
The scaled tail correction is bounded by $4w$ per entry. The scaled off-diagonal $2Gk/w$ has modulus at most $4\sqrt w$, since $|x|\le 3/(2\sqrt2)$. The direct remainders in all other entries, including the first two $k^2$ terms, are at most $w$ each. The row error is at most $4\sqrt w+15w$.

The last scalar pivot of $L_i$ is $x^2-1/2$, of modulus at least $3/8$ on the boundary. Inverting by this pivot gives $\|L_i^{-1}\|_\infty<140$ there: the first row is bounded by $32+(4\sqrt2)(1+4\sqrt2)8/3$, and the last by $(1+4\sqrt2)8/3$. The product with the error bound is less than 1. There is exactly one zero
$$
w^{3/2}/(2\sqrt2)< k_i < 3 w^{3/2}/(2\sqrt2).
$$
The number of negative eigenvalues of the reduced matrix drops from one to zero through the crossing.

### Outer crossing

Put $k=w y$, $y_* =1/(64\sqrt3)$ and take $|y-y_*|\le y_*/2$. Scale by $\operatorname{diag}(w^{-1/2},w^{-1/2},w^{-1})$. Now $|y|\le1/64$ and the last diagonal entry differs from $y^2$ by at most $w$ on the disk: the direct shift is $w/2+O(w^3)$ bounded by $w/2+w^3$, and the tail error at most $10w^2/3$. Therefore its modulus is at least $1/49152-w>1/52000$. Each scaled coupling to that last entry has modulus below $\sqrt w/4$, using $c_0<0.18$ and the scaled tail bound $4w^{3/2}$.

Eliminate this last entry analytically. The two-by-two block before elimination differs in row norm by at most $12w$ from
$$
L_o(y)=\begin{pmatrix}d_0&2\sqrt3\,y\\2\sqrt3\,y&d_0\end{pmatrix}.
$$
Indeed the diagonal direct error is at most $w/4096+w^2/12$, $|G-\sqrt3|<w$, and the two tail errors per row are each at most $4w$. The elimination contributes at most $2\cdot52000w/16=6500w$ per row. On the contour, $|d_0-2\sqrt3\,y|=1/64$ and $|d_0+2\sqrt3\,y|\ge3/64$, giving $\|L_o^{-1}\|_\infty\le128$. Since $128\cdot6512w<1$, exactly one zero satisfies
$$
w/(128\sqrt3)< k_o < 3w/(128\sqrt3).
$$
The remaining pivot is positive on the real interval. The negative count increases from zero to one. The two intervals are disjoint and both lie strictly between zero and $G/2$.
## 5. Flux and an optical transformation

Both roots yield exact solutions by back substitution. For a simple zero of a reduced Hermitian pencil, the derivative in its null direction is nonzero and has the sign of the crossing. This sign is unchanged by the constant congruences and by exact elimination. In fact if $J(k)$ reconstructs the eliminated components, then $S=J^\dagger HJ$ for real $k$ and at a null vector $v$ one has $HJv=0$, so the two terms from differentiating $J$ give zero in $v^\dagger S'v$.

For the Bloch null function $f$,
$$
\langle f,H'(k)f\rangle=2\langle f,(G(-i\partial_\theta)+k) f\rangle .
$$
Half of this expression equals the longitudinal average of $\operatorname{Im}\int_0^\pi\overline\psi\,\partial_x\psi\,dy$, which is proportional to transported time-averaged power by a common positive factor. Its integrand after transverse integration is independent of $x$, by the real scalar wave equation and the walls. Hence $k_i$ carries positive power and $k_o$ negative power. Complex conjugation reverses the current and the Bloch wave number. Two right-going modes are therefore $k_i,-k_o$, and their time reverses are left-going. This also explains why merely counting positive wave numbers would not suffice.

The associated Hermitian flux pairing is
$$
\mathcal J(\psi,\varphi)=\frac1{2i}\int_0^\pi
(\overline\psi\,\partial_x\varphi-\partial_x\overline\psi\,\varphi)\,dy .
$$
It is constant by Green's identity. Advancing a period multiplies it by $\exp(i(k_\varphi-k_\psi)P)$, so modes of distinct multipliers are exactly flux-orthogonal. All four multipliers are distinct. Normalize each mode to absolute power one.

Take a segment of $M$ cells between port planes at identical phases of the lattice, with the same periodic medium continuing as matched leads. This defines a one-coordinate two-mode relay. The reference strip uses its own matched uniform modes with the same wall conditions and the same frequency. Its input amplitudes are the incoming right-going modes on the left and incoming left-going modes on the right. Output amplitudes are the outgoing modes at the opposite planes in the corresponding local bases. No change of material, port transformer, or matching layer is inserted. The actual extended solutions just constructed give the map
$$
\binom{b_L}{b_R}=
\begin{pmatrix}0&D_M\\ D_M&0\end{pmatrix}\binom{a_L}{a_R},
\qquad D_M=\operatorname{diag}(e^{ik_iMP},e^{-ik_oMP}).
$$
Any homogeneous solution with outgoing conditions and no input can contribute no outgoing propagating power, by flux conservation. Thus there is no ambiguity in these output amplitudes. The map is symmetric and unitary. It transports a two-component coherent pattern from one end to the other with known phases. If desired, the output modal basis can include those phases. Choosing orthonormal combinations on either side also preserves the two singular values.

For every singular-value threshold $0\le\tau<1$, the two directed blocks each count two on these ports, while the uniform reference has one channel each way. This holds for arbitrarily large $M$ and any coherent superposition within one incident direction. In particular it does not result from exponentially small transmission across a small gap or from discarding the decay of a below-cutoff solution. It uses a very small detuning and matched periodic leads. The argument gives no useful broadband or fabrication tolerance guarantee.

## 6. Stronger local condition and the scope of the example

There is another possible interpretation of the exclusion of near fields. Freeze the index profile at a cut $x=x_c$ and diagonalize
$$
T_c=-\partial_y^2-k_0^2 n(x_c,y)^2
$$
with the same confinement. By the variational principle its number $m_c$ of negative eigenvalues is at most the homogeneous propagating count $m_{\max}$, since the form increases when the index decreases. Expand the field and its longitudinal derivative in that transverse basis. Normalize all fluxes by the same power factor as the ports. For eigenvalues $-\beta_j^2<0$ and Cauchy data $u_j,v_j$ write $u_j=(a_j+b_j)/\sqrt{\beta_j}$ and $v_j=i\sqrt{\beta_j}(a_j-b_j)$. Their net power is $|a_j|^2-|b_j|^2$. Include zero eigenvalues in the remainder.

For a one-sided excitation $z$ and cross transfer $T$, let $Fz,Gz$ denote these two vectors of open coefficients and $q_{\rm rest}(z)$ the net forward flux from all remaining terms $\operatorname{Im}\overline{u_j}v_j$. Conservation or passivity with no bypass gives
$$
\|Tz\|^2\le \|Fz\|^2-\|Gz\|^2+q_{\rm rest}(z).
$$

If $q_{\rm rest}(z)\le\tau^2\|z\|^2$ for every input in $\ker F$, the number of singular values above $\tau$ is at most $m_c$. Otherwise the high-transmission input subspace of dimension greater than $m_c$ intersects $\ker F$ nontrivially, contradicting this inequality. In particular zero net closed-sector transport for every coherent input suffices. The other direction follows by reversal. More quantitatively, if $s_{m_c+1}(T)>\tau$, some unit input with zero forward open coefficient requires $q_{\rm rest}\ge s_{m_c+1}(T)^2$.

For our guide $m_c\le1$ at every cut. A coherent combination of the two unit-transmission modes therefore has at least one unit of positive closed-sector flux in that *frozen* expansion. The combination depends on the cut. Those transverse coordinates are coupled by the longitudinal periodicity. They are not independent decaying transmission channels of the actual guide. Even at a periodically repeated cut the relevant superposition can change with propagation.

Thus the comparison fails for actual propagating Bloch transmission with matched ports. It holds under the stronger local flux restriction. We give these conclusions separately because an exclusion of direct source-to-detector evanescence need not impose a sign on the flux of a chosen subset of transverse coordinates at each interior slice. If ordinary free-space entrance and image planes or uniform leads are additionally required, the matched-port construction alone does not address that interface problem.

## 7. Context and checks

[Borisov and Pankrashkin](https://arxiv.org/abs/1211.5786) study weakly perturbed periodic waveguides and the positions of spectral edges. Their [coupled-strip example](https://arxiv.org/abs/1203.0201) illustrates split band edges. The question here is the directional power count in a fixed strip with a pointwise index ceiling. The construction places one weak layer near a transverse node and certifies two different root scales including the infinite tail. The related [PC-429 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/115) concerns transfer dimensions at several frequencies. Here we use a single frequency and test the physical propagation capacity itself.

The [rational checks](verify.py) verify the scalar bounds used for the disks and the smallness conditions. The [optional Fourier comparison](modes.py) independently locates the crossings in finite truncations. It uses the specified detuning directly. The infinite-dimensional proof is in Sections 3–5.
