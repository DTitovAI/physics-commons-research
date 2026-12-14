# A radial flux constraint for the stationary Navier–Stokes Liouville problem

Denis Titov · Independent researcher · AI-assisted written result for independent review

## 1. Main consequences

Consider the whole-space problem in [Problem 58](https://openrsi.foundation/openrsi-physics/#task-frontier-ns-liouville)
$$
 -\Delta u+(u\cdot\nabla)u+\nabla p=0,\qquad \nabla\cdot u=0\quad\text{in }\mathbb R^3.
$$
Let the velocity be smooth, $u(x)\to0$ uniformly at infinity, and $\int|\nabla u|^2<\infty$. There is no force. Write $\omega=\nabla\times u$, $D=\int|\omega|^2$, and $u_r=u\cdot x/|x|$ for $x\ne0$. Under these assumptions $D=\int|\nabla u|^2$. All radii below can be taken sufficiently large.

**Theorem 1.** A nonzero solution necessarily satisfies, with a universal $c>0$,
$$
 \left(R+R^{-1}\int_{R<|x|<2R}|u_r|\,dx\right)
 \int_{|x|>R}|u\times\omega|^2\,dx\ \ge c D^2.                       \tag{1}
$$
One can replace the squared cross product by the squared positive part of its projection onto $-\nabla h/|\nabla h|$, where $h=-p-|u|^2/2$ after normalizing $p$ at infinity. Take this positive part to be zero at critical points of $h$. The proof also locates the required contribution in a thin band of $h$.

**Theorem 2.** In particular the only such velocity satisfying
$$
 |u(x)|\le C |x|^{-2/3}
 \big[\log |x|\,\log\log |x|\big]^{1/3}                              \tag{2}
$$
outside some sufficiently large ball is zero. There is no smallness restriction on $C$ and no additional derivative, pressure, or symmetry assumption. Formula (2) may include any fixed finite number of further iterated logarithms in the product. See [the summation and extensions](shells.md). These are conditional Liouville results. No decay rate in (2) is assumed by the original question.

## 2. Normalization and identities

The standard homogeneous Sobolev inequality gives $u\in L^6$ (the additive constant is fixed by decay). For example apply Sobolev to the compactly supported positive and negative parts of each component above a threshold and let the threshold decrease to zero. The $L^2$ div-curl identity applied to large cutoffs of $u$ yields the formula for $D$. The cutoff error tends to zero by the $L^6$ tail and a scaled cutoff with bounded $L^3$ gradient.

Normalize $p$ to be the double Riesz transform $\sum_{ij}\mathcal R_i\mathcal R_j (u_i u_j)$, in $L^3$. To justify this choice, the pressure gradient obtained by projecting $-(u\cdot\nabla)u$ onto gradients belongs to $L^2$, since $u$ is bounded and $\nabla u\in L^2$. It is the distributional gradient of the displayed double transform, by the divergence equation and the Fourier multiplier formulas away from zero frequency, with no polynomial term since the scalar is in $L^3$ and the projected vector is in $L^2$. Equivalently, differentiate the double transform on $u_i u_j$ using its $L^2$ first derivatives. The difference from the actual gradient is harmonic, and belongs to $L^2+\dot H^{-1}$ by the momentum equation. Such a harmonic distribution is zero, since its Fourier transform is supported at zero and locally integrable. The pressure therefore differs only by a constant.

For clarity, the normalized pressure tends uniformly to zero. On unit balls tending to infinity the interior Stokes estimates with the $L^2$ forcing $-(u\cdot\nabla)u$, the $L^2$ velocity and $L^2$ pressure give local $W^{2,2}$ velocity and $W^{1,2}$ pressure tending to zero on slightly smaller balls. Thus $\nabla u$ tends to zero locally in $L^6$ there. A second interior estimate in $L^6$, using also $p\in W^{1,2}$ on those balls, gives $W^{1,6}$ pressure tending to zero on the inner balls. The embeddings have fixed constants. An alternative whole-space derivation follows from $\Delta u\in L^2$, $\nabla u\in L^6$ and the gradient projection in $L^6$. In the last route one uses the bounded gradient of $p$ in $L^6$ for uniform Hölder continuity and $p\in L^3$ for decay.

The Bernoulli and vorticity identities are
$$
 (-\Delta+u\cdot\nabla)h=|\omega|^2,\qquad
 \nabla h=\operatorname{curl}\omega-u\times\omega .                  \tag{3}
$$
Indeed $\Delta p=-\partial_i u_j\partial_j u_i$, $\Delta(|u|^2/2)=|\nabla u|^2-u\cdot\nabla h$, and $-\Delta u=\operatorname{curl}\omega$. By the minimum principle and decay, $h\ge0$. On the nonzero branch $D>0$ and the strong principle gives $h>0$. Also $\nabla h\in L^2$ by the pressure estimate.

## 3. A conserved amount of Bernoulli gradient in every small band

For $\tau>0$ put
$$
 g_\tau(s)=\min(1,\max(0,(s-\tau)/\tau)),\qquad
 d\mu_\tau=\tau^{-1}{\bf1}_{\tau<h<2\tau}|\nabla h|^2\,dx .
$$
Testing the scalar equation against $g_\tau(h)$ gives
$$
 \mu_\tau(\mathbb R^3)=\int g_\tau(h)|\omega|^2\,dx\ \longrightarrow D.  \tag{4}
$$
The test and the primitive for the advection term are compactly supported since $h\to0$. The advection integral vanishes by incompressibility. This classical level balance is the starting point. Lipschitz tests are justified by the Sobolev chain rule, or by smoothing. No regular-value hypothesis is needed.

Use the complementary concave primitive $f_\tau(s)=\int_0^s (1-g_\tau(v))\,dv$. For $s\ge0$ it is between zero and $3\tau/2$. In distributions,
$$
 (-\Delta+u\cdot\nabla)f_\tau(h)=(1-g_\tau(h))|\omega|^2+\mu_\tau.       \tag{5}
$$
Both terms are positive measures. This retains the sign that is lost by bounding the absolute values in the untruncated equation.

## 4. Two spatial tests

Take $\chi(x)=\chi_0(|x|/R)$ with values in $[0,1]$, equal to one through radius $R$, zero beyond $2R$, smooth and nonincreasing. Write
$$
 A_R=R+R^{-1}\int_{R<|x|<2R}|u_r|\,dx,\quad
 B_R=\int_{|x|>R}|u\times\omega|^2\,dx .
$$
Testing (5) by $\chi$ gives
$$
 \int \chi\,d\mu_\tau\le\int f_\tau(h)(-\Delta\chi-u\cdot\nabla\chi)\,dx
 \le C_0\tau A_R .                                                   \tag{6}
$$
Here $C_0$ is fixed by the cutoff. Only the radial velocity enters. Even the positive part of $u_r$ suffices for this choice of cutoff.

For the complement set $\eta=1-\chi$. Use the second identity in (3), dot with $\eta\nabla g_\tau(h)$, and integrate. This vector test is compactly supported. The curl falling on a gradient vanishes, leaving exactly
$$
 \int\eta\,d\mu_\tau
 =\int \omega\cdot(\nabla\eta\times\nabla g_\tau(h))\,dx
 -\int \eta(u\times\omega)\cdot\nabla g_\tau(h)\,dx.                     \tag{7}
$$
One can justify (7) by approximating the compact scalar $g_\tau(h)$ in $W^{1,2}$ by smooth compactly supported functions. On the band $S_\tau=\{\tau<h<2\tau\}$, define $b=[-(u\times\omega)\cdot\nabla h/|\nabla h|]_+$ with the zero convention above. By Cauchy–Schwarz and (4),
$$
 \int \eta\,d\mu_\tau
 \le \sqrt{D/\tau}\left[
   \left(\int_{|x|>R,\ x\in S_\tau} b^2\,dx\right)^{1/2}
   +\frac{C_1}{R}\left(\int_{|x|>R}|\omega|^2\,dx\right)^{1/2}
 \right].                                                            \tag{8}
$$

## 5. Balance and the quantitative obstruction

Fix $C_0\ge1$ as in (6) and take $\tau=D/(4C_0 A_R)$. This tends to zero. For all sufficiently large $R$, (4) gives total mass at least $3D/4$ and (6) allows at most $D/4$ inside the cutoff. The last term in (8), including its prefactor, is $o(D)$ since $A_R/R^2\to0$ by uniform velocity decay. Hence for all sufficiently large $R$
$$
 \int_{|x|>R,\ \tau<h<2\tau} b^2\,dx
 \ \ge\ D\tau/16 =D^2/(64 C_0 A_R).                                 \tag{9}
$$
Dropping the band restriction and using $b\le|u\times\omega|$ proves (1). The constant comes from the spatial cutoff only. The radius at which the inequality starts may depend on the solution.

For an extension to general cutoff shapes and the relation to the Bernoulli level estimates in prior work, see [capacity](capacity.md) and [source notes](sources.md).
