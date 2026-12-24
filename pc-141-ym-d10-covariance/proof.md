# YM-D10 · Comparison of two arbitrary periodic cubes at a fixed regulator

[YM-D10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D10/) · [Hypotheses and sources](README.md) · [Changing the action](transport.md). This is a finite-volume inequality.

## 1. Measurable data and result

Take a four-dimensional isotropic Wilson action with coefficient $b\ge0$ on a rectangular torus, normalized product Haar measure, and plaquette energy $1-\mathrm{ReTr}(U)/m$. Take fundamental SU(2), $m=2$, with weight $\exp(-b\sum_P e_P)$ for these energies. All side lengths are integers. Write $Z(x)$ for its unnormalized partition function, $V(x)=\prod_i x_i$, $F(x)=\log Z(x)/V(x)$, and $F_s=F(s,s,s,s)$. Let $s\ge8$ be even. All comparisons in this note keep $b$, the spacing, the local functions and their offsets unchanged. No divisibility of $t\ge s$ by $s$ is needed.

Define the nonnegative number

```math
d_s=2\log Z(s/2,s,s,s)-\log Z(s,s,s,s).
```

It is minus the logarithm of the purity of the normalized half-period transfer on the spatial $s^3$. For a real bounded measurable gauge-invariant local word $W$ on $a\ge1$ independent copies of the gauge system use $\mu_s$ for expectation in the product measure. The support of all links must fit strictly inside a half-size cell $(0,s/2)^4$. Boundedness is required only at each finite regulator. Place the word there by translation.

Reflect in each of the four coordinate planes through zero, reversing the corresponding link orientations. This places 16 images $W_i$ in the $s$-cube, one in each orthant. Set $X_i=W_i-\mu_s W$ and

```math
B=\max\left(1,\sum_{J\subseteq\{1,\ldots,16\},\ |J|\ge2}
                    \left|\mu_s\prod_{i\in J}X_i\right|\right).
```

For $d_s\le1/676$ let $D=85\cdot687\,a\,d_s^2$. Then

```math
\boxed{\displaystyle
 \sup_{t\ge s}|\mu_t W-\mu_s W|
 \ \le\ \tfrac18 e^D\sqrt{B(1-e^{-D})}.} \tag{1}
```

The pressure input is on just the two indicated geometries. All marked moments are in the smaller cube. The floor of 1 in $B$ keeps the optimized parameter in the unit interval. The numerical threshold is sufficient only.

For a pair $A,B'$ use two independent replicas and

```math
W=(A^{(1)}-A^{(2)})(B'^{(1)}-B'^{(2)})/2 .
```

Its expectation is the connected pair on the original single copy. Arbitrary additive constants in either observable cancel at the level of each configuration. For disjoint probe supports no coincident insertion in one replica is needed. For separated smooth smearings one uses at most 32 insertions per replica. To avoid the moving reflection planes, place the supports at fixed positive physical distances from all four zero planes, with the upper edges still in a fixed compact set. For large physical sides this is possible with a fixed translation. All images lie near that same corner on the unwrapped torus. For an exact lattice translation use periods in reference units and a translation by an integer number of reference units as in D6. The smearing grid and all reflected tests then have fixed physical coordinates. Reflected local words must be among the controlled labels, or be bounded separately. Translation and reflection invariance of the measure alone do not assert joint convergence for the enlarged list.

## 2. A finite pressure estimate

The transfer in any coordinate direction is positive trace class. Splitting spatial plaquettes equally across adjacent steps gives the Wilson transfer. The cross kernel before gauge averaging is the product over spatial links of $\exp[b(\langle u,v\rangle-1)]$, where the real normalized trace inner product gives unit-length links. It is a Gram kernel of $\exp(\sqrt b\langle z,u\rangle-b)$ for a standard Gaussian $z$, with finite integrated squared norm. Projection by gauge averaging commutes with that kernel, and multiplication on the two sides by the spatial half-weights preserves positivity. Integration over temporal links gives this projection. Thus all directions admit the same trace description. See also the [transfer construction for YM-E9](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md). In a marked slab the kernel with the word inserted has an adjoint given by the reflected conjugate word. These kernels are Hilbert–Schmidt by domination with the unmarked kernel times a finite constant. We apply positivity only to unmarked transfers and to products with an adjoint.

For fixed transverse sides $y$ write $r(u;y)=Z(u,y)/\Lambda(y)^u-1$ with $\Lambda$ the top transfer eigenvalue counted once. Then $r(v;y)\le r(u;y)^{v/u}$ for $v\ge u$. Also $F$ decreases in each coordinate by monotonicity of sequence norms. The diagonal limit $F_\infty$ exists since the action per site is bounded. Along any axis

```math
0\le F(u,y)-F(v,y)\le \log(1+r(u;y))/(u\prod y_i),\quad v\ge u.
```

This proof of the scale step follows the transverse-side comparison of [H.-M. Yu, §4](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md), with the pressure excess as output.

Put $d(y)=2\log Z(s/2,y)-\log Z(s,y)$. Since $r(s;y)\le r(s/2;y)$,

```math
\log(1+r(s/2;y))\le d(y),\qquad r(s;y)\le(e^{d(y)}-1)^2 .
```

Start at $y=(s,s,s)$. When one unchanged side $s$ is enlarged to a value in $[s,2s]$, the first density in $d(y)=s(\prod y_i)(F(s/2,y)-F(s,y))$ can only decrease. In the second density the cost is bounded using the identical spectrum of the axis being changed and the designated axis, since both then have length $s$. Therefore

```math
d(y')\le2d(y)+2\log(1+r(s;y))\le2d(y)+2(e^{d(y)}-1)^2 .
```

For $d(y)\le1/16$, $e^{d(y)}-1\le16d(y)/15$ and the right side is at most $9d(y)/4$. Three steps from $d_s\le1/676$ stay in this range and give $r(s/2;y)\le13d_s$ for every transverse triple in the interval. Thus

```math
d_{2s}\le2r(s;(2s)^3)\le338 d_s^2\le d_s/2,\quad
 s^4(F_s-F_{2s})\le4(13d_s)^2 .
```

The second bound sums the four directional costs at initial length $s$, each with transverse sides between $s$ and $2s$. Summing over doubled scales, with volume factor $2^{-4j}$ and squared tail factor $2^{-2j}$, proves

```math
G_{2^j s}:=(2^j s)^4(F_{2^j s}-F_\infty)
 \le687\,d_{2^j s}^2\le687\,4^{-j} d_s^2 .\tag{2}
```

## 3. Replication with a remainder in each direction

This step keeps the number of distinct small-cube readings fixed even for arbitrarily sparse physical periods. Fix $t\ge s$. Choose the largest power of two $k\le t/s$, so $ks\le t<2ks$. Let $x_j$ have its first $j$ sides equal to $ks$ and the rest equal to $t$, $V_j=V(x_j)$. Start with a real word $Y$ in the half-cell. Let $I_j$ be the unnormalized integral with the word replicated by alternating reflections in the first $j$ directions, $2k$ copies per processed axis. All unprocessed coordinates still have the original support. For $a$ replicas the empty integral is $Z(x_j)^a$.

In the next direction the first marked half-cell defines an operator $A$ of duration $s/2$. Use $T$ for the unmarked product transfer in that direction. With $u=2k(t-s/2)/(2k-1)\ge t$, trace Hölder gives

```math
|I_j|=|\mathrm{Tr}(A T^{t-s/2})|
 \le (\mathrm{Tr}[(AA^*)^k])^{1/(2k)}
       (\mathrm{Tr}\,T^u)^{1-1/(2k)}
 \le I_{j+1}^{1/(2k)}
  \exp\{a(V_j-V_{j+1}/(2k))F(x_j)\}.\tag{3}
```

For the first inequality take the diagonal in an eigenbasis of $T$, with eigenvalues $\lambda_i$. Apply scalar Hölder to $A_{ii}$ and $\lambda_i^{t-s/2}$. Cauchy–Schwarz followed by Jensen's inequality for the spectral measure gives

```math
\sum_i|A_{ii}|^{2k}\le\sum_i\langle i,A^*A i\rangle^k
  \le\mathrm{Tr}[(A^*A)^k]=\mathrm{Tr}[(AA^*)^k].
```

The last trace is exactly the integral of the alternating marked and reflected slabs of total duration $ks$, including the replicas already placed along the earlier axes.

The last inequality in (3) uses the sequence norm of the spectrum at $u$ versus $t$, with the *same* transverse sides. Real powers serve only for this inequality. No fractional-period lattice is used. Empty contributions have to be normalized before comparing the powers.

At $j=4$ all four directions are exactly tiled. Shorten each from $ks$ to $s$ holding the other sides fixed. One period operator is $AA^*$, since the two successive half-cells are adjoint. The scalar inequality $\mathrm{Tr}[(AA^*)^k]\le(\mathrm{Tr}[AA^*])^k$ applies each time. Hence $I_4\le I_*^{k^4}$ where $I_*$ is the integral of all sixteen reflected copies of $Y$ on side $s$.

Set $J_j=|I_j|\exp(-aV_j F_t)$. In particular $J_0=|\mu_tY|$. Dividing (3) by the reference pressure factors gives

```math
J_j\le J_{j+1}^{1/(2k)}
 \exp\{a(V_j-V_{j+1}/(2k))(F(x_j)-F_t)\}.
```

The term for $j=0$ in the exponent vanishes. Iterate and raise to 16. The final power on $I_*$ is $16k^4/(2k)^4=1$, and $V_4/k^4=s^4$. Thus

```math
|\mu_t Y|^{16}\le e^{a H}\mu_s\prod_{i=1}^{16}Y_i,\qquad
 H=s^4(F_s-F_t)+16(1-s/(2t))\sum_{j=1}^3
        \frac{V_j}{(2k)^j}(F(x_j)-F_t).\tag{4}
```

The coefficient $1-s/(2t)$ equals $1-V_{j+1}/(2kV_j)$. No logarithm of a possibly zero marked integral is taken. Monotonicity gives $0\le F(x_j)-F_t\le G_{ks}/(ks)^4$. Also $V_j/(ks)^4<2^{4-j}$. Consequently

```math
H\le G_s+16(4+1+1/4)G_{ks}\le85\cdot687\,d_s^2 .
```

Only the last bound requires the seed in §2. For $t=ks$ the sum in (4) vanishes. For general sides omitting it without a further argument would not follow from (3).

## 4. Linearization

Choose $Y=1+z(W-\mu_s W)$. Reflections preserve each individual expectation, so the linear coefficient on the right of (4) is zero. For $|z|\le1$ the product expectation is bounded above by $1+Bz^2$. Choose the sign so $z(\mu_tW-\mu_sW)\ge0$. Bernoulli's inequality yields

```math
16|z|\,|\mu_tW-\mu_sW|\le e^D-1+e^D Bz^2.
```

Taking $|z|=\sqrt{(1-e^{-D})/B}$ proves (1). At $D=0$ take a limit as $z\to0$. The same calculation works with any valid nonnegative upper bound on $aH$. For the application, real and imaginary test functions can be treated separately.

The bound concerns the full lattice words. It does not bound the separated continuum limit by a cutoff-dependent supremum of a renormalized insertion. Its inputs may still be hard to prove. In particular the small pressure condition, the marked moments and preservation of calibration all require examination on the actual trajectory.
