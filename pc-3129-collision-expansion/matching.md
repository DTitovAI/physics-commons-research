# 4. Zero forcing charge and the four-point tail

Continue with the compactly supported smooth isotropic covariance of [Section 3](outer.md) and now assume $\int\chi=0$. We give the allowed expansion at a fixed separated shape, with a power exclusion that does not require numerical four-body roots. Let $\eta_4>0$ be any number strictly below the smallest positive real part of a regular four-point homogeneous root (use any finite positive number if none). The finite-strip theorem ensures such a gap. Write
$$
 b_*=\begin{cases}3\gamma&0<\gamma\le1,\\2\gamma&1<\gamma<2.\end{cases}
$$
For any $0<\alpha<\min(b_*,\beta+\eta_4)$ we obtain
$$
 |F_4(RX)|\le C_{\alpha,K}R^{-2d-\alpha} \qquad (X\in K), \tag{15}
$$
on compact sets $K$ of pairwise distinct configurations. For example $d=3,\xi=4/3$ gives every decay power strictly below $8$. This is an upper bound in the all-distances-large regime. A configuration keeping two close pairs while their centers separate is a different limit. We also give a finite-order prescription to continue past the bound. We do not claim that the first allowed coefficient is nonzero.

## 4.1. Subtract the two-point products

Put $f=F_2$. By Section 3 it is compactly supported and $|\nabla f(p)|\le C |p|^{\gamma-1}$ near zero, so $\nabla f\in L^2$. For each of the three pairings use the two difference vectors and the displacement $z$ of the centers as coordinates. Source differences are denoted by $\varepsilon p,\varepsilon q$, where $\varepsilon=1/R$. Define
$$
 B_\varepsilon(z;p,q)=\varepsilon^{-2}
  \sum_{\sigma,\tau=\pm1}\sigma\tau
       D\big(z+\varepsilon(\sigma p-\tau q)/2\big),\qquad
 S_\varepsilon=B_\varepsilon:(\nabla f(p)\otimes\nabla f(q)).
$$
The kernel in these coordinates includes the volume Jacobian. For sufficiently small $\varepsilon$ the Wick products vanish at $X$ and
$$
 F_4(RX)=-\varepsilon^{2d}\sum_{\rm pairings}
     \int G_4(X;\varepsilon p,\varepsilon q,z)
              S_\varepsilon(z;p,q)\,dp\,dq\,dz . \tag{16}
$$
Indeed applying the four-point operator to the sum of products of $f$ at the scaled differences gives exactly the scaled sources in (9) plus the displayed mixed derivatives. The difference of the two covariances in each slot is important. To apply the Green identity first cut off the products at center distance $L$ and use the weak form. The extra terms on $|z|\asymp L$ have one or two cutoff derivatives and coefficients at most $O(L^\xi)$, with integrable factors in $p,q$ for fixed $\varepsilon$. Section 3 gives $G=O(L^{\gamma-3d})$ there, so their integrals tend to zero. The products lie in the local energy space and have no radial flux source at zero by the explicit two-point formula. Compactly supported tests in this argument can also be justified by testing against a potential of a regularized point mass off their support, then passing by the local energy bounds. The resulting integrals converge absolutely.

The kernel $B_\varepsilon$ has zero divergence in the first slot with respect to $p$ and in the second with respect to $q$. Consequently $S_\varepsilon$ has zero mean on each sphere of $p$ at fixed $q,z$, and likewise for $q$. This follows by the divergence theorem on a ball, since $\nabla f$ is radial. The identity extends through any cusp by solenoidal regularization. Also $S_\varepsilon$ is separately even in $p,q$, so we may take the part of $G$ even under both pair swaps. Thus only terms with **nonconstant angular dependence in each of the two variables** contribute. For bounded $p,q$,
$$
 |B_\varepsilon|\le C(|z|+\varepsilon)^{-\gamma}.
$$
Use homogeneity at $|z|\lesssim\varepsilon$ and two finite differences otherwise. On $|z|\ge C_0\varepsilon$ with $C_0$ large compared with the support radius the expansion is $|z|^{-\gamma}$ times an even power series in $\varepsilon/|z|$, with bounded Taylor remainders of every finite order. Each term still has the angular cancellation after contraction.

## 4.2. The product of two pair operators

For clarity we derive the regular free degrees in the two-pair pencil. Use orders $l_1,l_2$ of the separate harmonics and let $u_l$ be the regular root from Section 2.1. In the even sector $u_0=0$ and $u_l\ge u_2>2$ for even $l>0$ by substitution of $2$ in the indicial equation. Factoring out $|p|^{u_{l_1}}|q|^{u_{l_2}}$ and the two harmonics, put $s_1=|p|^\gamma$, $s_2=|q|^\gamma$, $a_i=(d+2u_{l_i})/\gamma$. The residual operator up to the common factor $-(d-1)\gamma^2$ is
$$
 \sum_i (s_i\partial_{s_i}^2+a_i\partial_{s_i}).
$$
In $s=s_1+s_2$, $v=s_1/s$ this is
$$
 s\partial_s^2+(a_1+a_2)\partial_s+
 s^{-1}\{v(1-v)\partial_v^2+[a_1-(a_1+a_2)v]\partial_v\}.
$$
The bracket has eigenvalues $-k(k+a_1+a_2-1)$, $k\ge0$, with Jacobi polynomial eigenfunctions. Indeed it is symmetric on polynomials for $v^{a_1-1}(1-v)^{a_2-1}dv$, triangular by degree, and polynomials are dense there. The measure is the one obtained after factoring out the two powers in the original squared norm. The separated polynomial tests are allowed in the weak equation on compact $s$ annuli: radial cutoffs at either axis cost vanishing energy, and the nonnegative powers have finite energy. More explicitly their single-variable derivatives near an axis are bounded by a constant times $r^{u_l-1}$ for $l>0$ and $r^{\gamma-1}$ for $l=0$, with vanishing conormal flux. One can therefore transfer the operator to each such test by cutoff and the form pairing. Projecting against them gives the ordinary Euler equations in $s$. The roots for the remaining degree in $s$ are $k$ and $1-a_1-a_2-k$, distinct since $a_i>1$. Thus the nonnegative degrees in the original variables are precisely
$$
 u_{l_1}+u_{l_2}+\gamma k,\qquad k=0,1,\ldots . \tag{17}
$$
The other roots give the negative reflected degrees. There are no free log chains for this product. The change of radial variable is legitimate on annuli because $s^{1/\gamma}$ and the Euclidean radius are comparable, with radial dilation acting by the same factor on both.

Now apply the harmonic version of (10) to the Green function near the two-pair diagonal with $|z|$ bounded above and below. In this case the same-pair internal–center coefficient vanishes: the two self-covariances are equal and the cross covariance is symmetric. The terms of smallest positive shift are the following.

* The shift $\gamma$ has a center operator depending only on $z$, mixed pair–center terms linear in their own pair vector, and a pair–pair term bilinear in the two vectors. The latter differentiates once in each.
* The shift $2$ from internal $D(p),D(q)$ multiplies center derivatives, with separate summands for the two pairs. Remaining Taylor corrections have shifts at least $\gamma+2$ by parity. One may verify this directly by expanding $D(z+(\sigma p-\tau q)/2)$ and averaging or differencing each sign. The nondivergence form is valid here by incompressibility.

A constant in the two normal variables can therefore generate at first shift $\gamma$ only a radial term. All free terms of degree $\gamma$ are radial as well. At degree $2\gamma$ the shift-$\gamma$ operator acting on a radial function of the form $C_1(z)|p|^\gamma+C_2(z)|q|^\gamma$ can create angular dependence in at most one variable. This form at degree $\gamma$ follows from (17) and the explicit particular obtained by applying a pair operator to $|p|^\gamma$. Inversion respects separate rotations of each pair since $L_0$ does. A shift of $2$ applied to a constant likewise produces at most one nontrivial slot. No free term with two nontrivial slots occurs below $4$. For $\gamma\le1$ every free term with only one nontrivial slot starts above $2$, so its first shifted term is above $3\gamma$. Between $2\gamma$ and $3\gamma$ any correction of order $2$ has only the constant available as input when that correction can occur strictly below $3\gamma$. For $\gamma>1$ and orders strictly below $2\gamma$, the order-$2$ term again acts only on a constant and the remaining shifts are too large. Thus after angular cancellation all degrees strictly below $b_*$ are absent.

## 4.3. Uniformity at the meeting of the two limits

Let $\eta_4$ be as above and let $G=G_4(X;\cdot)$, uniformly for $X$ in a fixed compact set of distinct shapes. At the full diagonal $G$ is locally bounded harmonic. By (10) it is a constant plus an error of size $O(s^{\eta_4})$ in scaled $L^2$ on annuli of radius $s$ near zero. It has the same pointwise order there by the interior supremum estimate applied after a fixed annular dilation. Remove the constant by angular cancellation. On $|z|\lesssim\varepsilon$ the contribution to the integral in (16) before the prefactor is thus $O(\varepsilon^{\beta+\eta_4})$.

On $|z|\asymp s$, $C_0\varepsilon<s<c$ with $c$ fixed small, apply the two-pair expansion to the harmonic function $G(X;s\,\cdot)-G(X;0)$ in a fixed annular tube. Here $G(X;0)$ means the constant term at the full diagonal. By the estimates of Section 2.3 its seminorm bounds through any fixed expansion order are $O(s^{\eta_4})$. In particular for any regular $a<b_*$ with $a>0$ the contribution after angular cancellation is bounded by
$$
 C s^{d-\gamma+\eta_4}(\varepsilon/s)^a .\tag{18}
$$
For this estimate pair the scaled remainder in $L^2(dp\,dq)$ on the fixed support with $|\nabla f(p)||\nabla f(q)|\in L^2(dp\,dq)$. The scaled ball estimate follows from the dyadic annulus bounds, including arbitrarily small $p,q$ as in Section 2.3. Center variables are integrated on a fixed shell. The same argument applies for $s\gtrsim1$ with $s^{\eta_4}$ replaced by $O(s^{\gamma-3d})$ at infinity by homogeneity and the separated Green bound. At intermediate scales the compact set of $X$ stays a fixed distance from the double-pair tube if it is chosen sufficiently narrow. The far shells are summable. Taking $a$ just above $\alpha$ and summing also the small shells gives (15).

## 4.4. How to compute beyond the bound

For every finite order, (16) has an expansion in powers and log powers. After removal of the common factor $\varepsilon^{2d}$ the allowed real or complex degrees are in the union
$$
 \{\,\beta+\lambda:\lambda\text{ a regular full four-point degree}\,\}
 \ \cup\ 
 \{\,\mu+2k:\mu\text{ an allowed harmonic two-pair fusion degree of Section 2},\
                         k\in\mathbb N_0\,\}. \tag{19}
$$
Terms killed by an angular mean are omitted. Equal powers from the two lists can produce additional logarithms. This is a spectral prescription for the coefficients, not a list of measured exponents.

To justify the prescription, split at $|z|=c$ as above. Outside use the partial expansion and the Taylor series with summable remainders from (18) at infinity. Inside first expand $G$ at the full origin through a regular weight $M$ larger than the desired order $J>0$. Each entire homogeneous polynomial-log chain $H_\lambda$ in that expansion is harmonic separately. It extends through the origin in local form energy since $2\Re\lambda+3d-\gamma>0$. In particular it is locally bounded by Section 1.4. The full remainder is still harmonic and $O(s^M)$ in scaled local energy and supremum on small annuli. In the region $|z|\le C_0\varepsilon$ its integral is $O(\varepsilon^{\beta+M})$. For $C_0\varepsilon\le |z|\le c$ expand that remainder in the partial variables to an order $J'$ strictly between $J$ and $\beta+M$, off all generated degrees. Uniform bounds follow from (18) with $M$ in place of $\eta_4$, now retaining the explicit terms below $J'$ and estimating the omitted part by $(\varepsilon/s)^{J'}$. For Taylor products take extra margin in each individual expansion. Integrate each retained partial coefficient down to $z=0$: on a shell its integral including its power is bounded by
$Cs^{\beta+M}(\varepsilon/s)^{\Re\mu+2k}$ times a fixed polynomial in $|\log(\varepsilon/s)|$. This follows by uniqueness under dilation of the partial expansion. Extending those coefficient integrals past $C_0\varepsilon$ to zero costs only $O(\varepsilon^{\beta+M})$. The sum of omitted shells is $O(\varepsilon^{J'})$.

For each retained full chain change variables $z=\varepsilon Z$. Homogeneity gives $\varepsilon^{\beta+\lambda}$ times a polynomial in $\log\varepsilon$ with coefficients given by integrals over $|Z|\le c/\varepsilon$ against $S_1(Z;p,q)$. The functions multiplying $S_1$ here are the dilation coefficients of the full chain, harmonic because the dilation of a harmonic function is harmonic. The part for bounded $Z$ is finite by local boundedness. At $|Z|=s\gg1$ dilate the full chain to $(p/s,q/s,\widehat Z)$, use its partial expansion and that of $B_{1/s}(\widehat Z;p,q)$, and integrate angles and $p,q$. Per $ds/s$ the powers are $s^{\beta+\lambda-\mu-2k}$ times polynomials in $\log s$. Restrictions to fixed $\widehat Z$ here are justified by center regularity with estimates in the pair variables. Integrate these elementary terms up to $c/\varepsilon$, using one additional log at zero power. Taking the partial expansion arbitrarily far makes the omitted tail integrable beyond any desired precision. Its integral to infinity contributes a constant to the full-chain coefficient, with its remaining tail bounded to the requested order. This proves (19) with a remainder $O(\varepsilon^J)$ for any cutoff off the real parts of the displayed sets. It also explains why an expansion just at distinct pair centers is insufficient.

