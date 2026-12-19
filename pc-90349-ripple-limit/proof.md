# A limiting variational law for randomly displaced coils with bounded current trim

Denis Titov · Independent researcher · PC-90349

## 1. Result and normalization

Take the model of [PC-90349](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90349) and [Zhang and Cui, *How much ripple survives current correction?*](https://github.com/DelicateNorman/coil-ripple-trim/blob/596941300cb20a6827f54266a67572b09560cda1/proof.md) (ZC). Write $N=2M+1$, $\lambda=\log N$, $\ell=\log\lambda$, $\tau=1/4$, $t=\tau/(2\ell+b)$. The shifts in pitch units are $tX_j$ for independent uniforms on $[-1,1]$. Currents are $w_j/N$ with $\sum w_j=N$ and $|w_j-1|\le\tau$. Put

$$
 m_n=N^{-1}\sum_j w_j e^{-2\pi i n(j+tX_j)/N},\qquad
 E_N=\min_w (2\sum_{n\ge1}(nK_1(n)I_1(n/2))^2 |m_n|^2)^{1/2}.
$$

We propose the following answer for every fixed real $b$. Frequencies on the limiting real line are in cycles per unit length, with Fourier kernel $e^{-2\pi i\xi x}$. Let $\gamma_E$ be Euler's constant. Define
$$
 \Lambda(v)=\log(\sinh(v)/v),\quad \Lambda(0)=0,\qquad
 I(u)=\sup_v(uv-\Lambda(v)).
$$
Use all real measurable profiles $y$ with $|y|\le1$ and $\int_{\mathbb R} I(y)\le1$. In particular $\|y\|_2^2\le2$ by $\Lambda(v)\le v^2/2$, and $|y|<1$ almost everywhere. For $\sigma=\pm1$ put

$$
 G_y(x,\sigma)=2\gamma_E
 +\int_{|x-z|\le1}\frac{\sigma\operatorname{sgn}(x-z)y(z)-1}{|x-z|}\,dz
 +\int_{|x-z|>1}\frac{\sigma y(z)}{x-z}\,dz. \tag{1}
$$

The middle integral is nonpositive and may be $-\infty$. For $r>0$ let
$$
 H(r)=\sup_{y,\mu}\int G_y(x,\sigma(x))\,d|\mu|(x),\qquad
 \sigma=d\mu/d|\mu|,\quad \|\mu\|_{\rm TV}=1,\quad
 \widehat\mu=0\ \text{on }(-r,r), \tag{2}
$$
over the profiles above and finite real signed Borel measures on the line.

**Theorem.** With the empty supremum below interpreted as zero,
$$
 \frac{\lambda}{N}(M+2\log E_N)\ \xrightarrow{\ \mathbb P\ }\
 D(b)=\sup\{r>0:H(r)>b-2\tau\log 2\}. \tag{3}
$$
The exact zero set in variational form is
$$
 [b_*,\infty),\qquad
 b_*=2\tau\log2+\sup_{r>0}H(r)\in\mathbb R. \tag{4}
$$
In particular the endpoint is included. Equivalently the constant uses (1)–(2) with the single requirement that the measure have **some open gap about zero**. There is no array size, random sample, retuning problem or unknown limit in this prescription. Section 4 of [the variational argument](variational.md) gives $b_*<3.51$ and $D(-14)\ge 1/16$. We give no decimal evaluation of $b_*$. The sign of the trim correction in (3) comes from the lower current limit. The factor $2\gamma_E$ comes from two harmonic sums on the grid.

ZC give the order of the loss in two extreme regimes, an unused-frequency obstruction, and a finite comparison with exact quadrature at two slightly different trims. We use their filtered equation, local mass estimate and finite comparison. The new steps concern the full range of missing bandwidths. We allow arbitrary unused modes in the necessity argument. For sufficiency we build a bounded correction from a low-frequency convolution and use separation. The same function $H$ occurs in both arguments.

## 2. Kernel convention

Fix a constant $\rho>0$ and define
$$
 k_\rho(x)=\frac{\sin(2\pi\rho x)}{2\pi\rho x}\frac1x.
$$
Let $G_y^\rho$ denote (1) with $1/(x-z)$ on the $y$ terms replaced by $k_\rho(x-z)$ and with the same subtracted singularity. This replacement changes no score in (2) when $\rho<r$. In fact
$$
 1/x-k_\rho(x)=\frac{1}{2\pi\rho}\int_0^{2\pi\rho}(2\pi\rho-u)\sin(ux)\,du .
$$
It is bounded and in $L^2$. Its convolution with a gap measure vanishes identically, and its absolute pairing against $|y|$ and $|\mu|$ is integrable by Cauchy–Schwarz. The filtered kernel has an integrable tail $O_\rho(|x|^{-2})$. Its integrand after subtraction is nonpositive inside the unit radius. This makes discarding very short distances an upper bound.

## 3. Passing between the field and a bandwidth

For $d>0$ put $K_d=\lfloor N/2-dN/\lambda\rfloor$ and call trim $\eta$ feasible through $K_d$ if one can integrate exactly, $m_n=\mathbf1_{n=0}$ for $|n|\le K_d$, at that trim. For fixed $d$ the following statements will be proved, with $a=b-2\tau\log2$.

1. If $H(r)<a$ for some $0<r<d$, then trim $\tau$ is feasible through $K_d$ with probability tending to one. See [sufficiency](sufficiency.md).
2. If $H(r)>a$ for some $r>d$, then trim $\tau+2N^{-3}$ is infeasible through $K_d$ with probability tending to one. See [necessity](necessity.md).

Both proofs use [the current estimates](currents.md). The [variational argument](variational.md) shows that $H$ is finite, bounded above, strictly decreasing, and tends to $-\infty$ as $r\to\infty$.

Here is the precise passage to (3). The field multiplier is between positive constant multiples of $e^{-n/2}$ by its Bessel asymptotic. Exact feasibility gives $E_N\le C e^{-K_d/2}$. Conversely if all moments through $K_d$ at trim $\tau$ are at most $N^{-4}$ in absolute value (excluding zero), form a vector with their negatives as normalized grid Fourier coefficients, zero elsewhere and at zero. Its Euclidean norm is at most $N^{-3}$. The inverse shifted interpolation transpose has norm at most two by the estimate in [currents.md](currents.md). Applying that inverse gives a correction of maximum norm at most $2N^{-3}$, preserving the total. Infeasibility at the relaxed trim thus gives $E_N\ge c N^{-4}e^{-K_d/2}$. These are the two implications of ZC Section 9. In the zero regime one needs the extra floor from ZC Section 7. For clarity the argument follows.

Interpolate $e^{2\pi i(M+1)x/N}$ at the shifted pitch coordinates by the unique degree-$M$ trigonometric polynomial $p(x)$ of period $N$. Let $h$ be that exponential minus $p$ and $g=p-e^{-2\pi i M x/N}$. By aliasing at the unshifted nodes and the inverse bound, $g$ has coefficient Euclidean norm $O(t)$. Hence $h$ has coefficient absolute sum $O(\sqrt N)$. The fraction of indices with $\sup_{|v|\le t}|g'(j+v)|>1$ is $O(t^2)$ by bounding the supremum by $|g'(j)|+\int_{-t}^t|g''(j+v)|\,dv$ and using grid Parseval at each common shift. A cyclic shift of the sample translates the interpolant up to phase. Thus index zero violates the derivative bound with probability $O(t^2)$.

Condition on all shifts except the zeroth. If any value with the good derivative bound permits all nonzero moments through $M+1$ to be at most $N^{-4}$, fix its $h$. The constant coefficient of $h$ is $O(N^{-7/2})$ since its weighted sample mean vanishes. At any other successful zeroth shift, the same $h$ has weighted mean $O(N^{-7/2})$ and vanishes at all other nodes. Its value at the new zeroth shift is therefore $O(N^{-5/2})$ by the positive lower trim. The imaginary derivative of $h$ throughout $[-t,t]$ is at least $2\pi-O(t^2)-1$. The conditional probability of good success is $O(N^{-5/2}/t)$. This proves $D_N\ge-O(\lambda^2/N)$ with probability tending to one.

For any $d>D(b)$ choose two radii strictly between $D(b)$ and $d$. At the second radius strict decrease gives $H<a$, so $D_N\le d+o(1)$ with high probability. For $0<d<D(b)$ some $r>d$ has $H(r)>a$, giving $D_N\ge d-o(1)$ with high probability. The extra floor suffices when $D(b)=0$. This proves (3)–(4) without assuming continuity of $H$ or stability under a change of trim at a critical bandwidth.
