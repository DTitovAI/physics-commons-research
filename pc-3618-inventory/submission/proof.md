# A sharp band minimax for small scatterers with a fixed material inventory

Denis Titov · Independent researcher · [PC-3618](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3618)

## 1. Scope and result

Use time convention $\exp(-ikt)$, vacuum speed one and the total **scattering** cross section for one unit plane wave with real linear polarization $e$ and direction $d_0\perp e$. A ball $B$ of radius $R$, volume $V$, contains an arbitrary measurable layout $D$ of one isotropic nonmagnetic dielectric or metal of volume $fV$, $0<f<1$, the rest vacuum. Material parameters are prescribed and independent of the layout. Write $\chi(k)=\epsilon(k)-1$ for the susceptibility of the passive medium. On the compact positive band $I$ suppose it is continuous with

$$
G(k)=\max_{0\le s\le1}\left|\frac{\chi(k)}{1+s\chi(k)}\right|<\infty.
$$

No denominator may vanish. This includes lossy metals. With a perfectly lossless negative permittivity the hypothesis generally fails. We allow changing geometry with $R$, with no feature-size bound. The material fraction stays exact. One structure must work for the whole band.

For a probability law $\nu$ on $[0,1]$ of mean $f$, set

$$
K_\nu(k)=\int\frac{t\chi(k)}{1+(1-t)\chi(k)}\,d\nu(t),\qquad
Q=\min_\nu \max_{k\in I} k^2\left|\frac{K_\nu(k)}{1+K_\nu(k)/3}\right|. \tag{1}
$$

This is a scalar mixture minimax without any shape variables. Define $x=kR$, $\delta(x)=3x^2+8x^3/9$, and assume $G(k)\delta(x)<1$ throughout the band. Set

$$
E_R=\sqrt{3/2}\,f\max_{k\in I} k^2
\left\{\frac{G(k)x+G(k)^2\delta(x)}{1-G(k)\delta(x)}+G(k)x\right\}.
$$

**Theorem 1.** With $S_R=\inf_D\sup_{k\in I}\sigma_{\rm sca}(D,k)$,
$$
  (Q-E_R)_+^2\ \le\ 6\pi S_R/V^2\ \le\ (Q+E_R)^2 . \tag{2}
$$
In particular (1) is exact to leading order for fixed materials and band as $R\to0$. The ratio to the geometric area is bracketed by $(8/27)R^4(Q\pm E_R)^2$ with the same positive-part convention on the lower side. The continuum of mixtures in (1) is needed because incident and radiated amplitudes can cancel before squaring. Section 5 gives a sharp bandwidth constant for a disappearing-loss family in which moving a small amount of spectral mass into the band changes that constant.

This solves a restricted suppression problem without a separate cloak. A prescribed core of the same material can be imposed in the lower bound (§4). For the broader passive class see the distinct bound in [#352](https://github.com/OpenRSI-Foundation/physics-commons/issues/352). A positive floor from nonzero volume alone cannot hold for arbitrary tensors. For example, a purely electric susceptibility proportional to $d_0d_0^T$ annihilates the chosen wave. The exact coefficient here is for a ball envelope, one scalar phase and vacuum.

## 2. Maxwell estimate uniform over shapes

Let $P$ on all of space be the orthogonal longitudinal projection, Fourier symbol $\hat q\hat q^T$, and $P_D$ its compression to $D$ by zero extension and restriction. At zero frequency the electric volume operator is $-P$. At positive frequency it is convolution with
$$
(k^2 I_3+\nabla\nabla^T)\frac{e^{ik|y|}}{4\pi |y|}.
$$
Indeed applying $\nabla\times\nabla\times-k^2I_3$ to this tensor gives $k^2 I_3$ times a point source, with the outgoing condition. The singular static Hessian includes its distributional contact term. After its subtraction, write the scalar difference as $ik\int_0^1e^{itk|y|}\,dt/(4\pi)$. Its radial first and second derivatives have moduli at most $k^2/(8\pi)$ and $k^3/(12\pi)$. There is no additional contact term, by integration on shrinking spheres. Thus the remaining tensor has norm at most $3k^2/(8\pi |y|)+k^3/(12\pi)$. Integrating to $2R$ and using the two-sided Schur test bounds its compression $H_k$ by $\delta(x)$.

For polarization density $p=\chi E$ on $D$, put $T=\chi(I+\chi P_D)^{-1}$, with $\|T\|\le G$ by spectral calculus. The equation and its static comparison are
$$
p=T(e\,e^{ikd_0\cdot y}+H_k p),\qquad p_0=Te .
$$
The stated condition makes the first equation uniquely solvable by a norm series. Its outgoing volume potential yields the Maxwell field. Conversely subtracting that potential from a scattering solution leaves the unique free incident field, by uniqueness of entire outgoing free waves. In $L^2(D)$,
$$
\|p-p_0\|\le\sqrt{fV}\,(Gx+G^2\delta)/(1-G\delta),\qquad
\|p_0\|\le G\sqrt{fV}.
$$
The far electric amplitude at $\theta$ is $k^2(I_3-\theta\theta^T)\int_D e^{-ik\theta\cdot y}p(y)\,dy/(4\pi)$, directly from the kernel. Its squared sphere norm is the scattering cross section. For constant vector $v$ the squared sphere norm of $(I_3-\theta\theta^T)v$ is $8\pi |v|^2/3$. With $a=V^{-1}\int_Dp_0$, the triangle inequality and $|e^{-ik\theta\cdot y}-1|\le x$ therefore give
$$
\left|\sqrt{6\pi\sigma_{\rm sca}}/V-k^2|a|\right|\le E_R . \tag{3}
$$
In particular the approximation error remains controlled along arbitrarily fine laminates.

## 3. Every layout gives one mixture, and every mixture can be approached

Use the inner product normalized by $V$, conjugate linear in the first argument. Rescale to a unit ball if needed. On the ball put $v=1_B e$. Then $P_B v=v/3$, since the Newton potential of the uniform ball is constant minus $|y|^2/6$ inside. This follows from radial symmetry and the Poisson equation. Subtract the one-dimensional contribution
$$
L=P_B-\tfrac13 vv^*,\qquad 0\le L\le I-vv^*,\qquad Lv=0 .
$$
Write $S$ for its compression to $D$ and $w=1_D e$. Its scalar spectral measure $\mu$ at $w$ has mass $f$. From $I-S\ge ww^*$,
$$
\int\frac{d\mu(s)}{1-s}\le1 .
$$
Indeed sandwich by $(I-S+\varepsilon I)^{-1/2}$ and pass to the limit. Push $d\mu(s)/(1-s)$ to $t=1-s$ and add the remaining probability at zero. This gives exactly the mean constraint in (1). Thus $\langle w,\chi(I+\chi S)^{-1}w\rangle=K_\nu$. Adding back $ww^*/3$ by the rank-one inverse identity yields
$$
e^Ta=K_\nu/(1+K_\nu/3).
$$
This gives the lower direction. A useful uniform denominator check for **any** such law is to represent $S$ by multiplication by $1-t$ on $L^2(\nu)$ and $w$ by $\sqrt t$. Then $S+ww^*/3$ is a positive contraction by Cauchy–Schwarz. Invertibility follows as before, and $|(1+K_\nu/3)^{-1}|\le1+fG/3$ by the same identity. Continuity on the compact band, equicontinuity in $k$ over probability laws and weak compactness give the minimum. Splitting each $t$ onto its two adjacent grid nodes with the same mean approximates the objective uniformly by finite mixtures. In particular the error in $K$ is at most the mesh times $\max_{s,k}|\chi(1+\chi)/(1+s\chi)^2|$, followed by at most a factor $(1+f\max G/3)^2$ for the fraction.

**Construction.** Take atoms $t_j$ with probabilities $c_j$. Inside the ball form parallel periodic stripes normal to a unit $b\perp e$, indicators $m_j$ of relative widths $c_j$. Within stripe type $j$ put much finer layers normal to $e$ with binary indicator $h_j$ and duty $t_j$. Use $D$ given by $\sum_j m_j h_j$ in $B$. First shrink the fine period at fixed stripe period, then shrink the stripe period, using a diagonal sequence. For constants $a_j$ bounded independently of the periods, let $p=1_B e\sum_j m_j h_j a_j$, $\bar p=\sum_j c_j t_j a_j$. In $L^2(B)$,
$$
P_B p=1_B e\left(\bar p/3+\sum_j m_j(h_j-t_j)a_j\right)+o(1).
\tag{4}
$$
To justify this, a zero-mean rapid modulation along a unit vector $n$ times a fixed square-integrable bounded-support amplitude sees the projection $nn^T$ in the limit. For a Fourier harmonic, translate the Fourier transform and use dominated convergence with Plancherel. For these bounded step modulations use trigonometric approximation in one period and periodic averaging of the squared error against the squared amplitude (first for boxes, then bounded approximants and integrable weights). This proves the fine part of (4). For the coarse zero-mean part $bb^Te=0$. The constant part uses the ball identity. Volume fractions converge by the same averaging. Correct any volume defect on a set of vanishing relative volume by adding or removing material. The bounded trial density changes by $o(1)$ in norm. Formula (4) on the common part still holds to that accuracy, and on the changed set the explicit right side is bounded, so the residual there is also $o(1)$.

Choose
$$
a_j=\frac{\chi}{1+(1-t_j)\chi}\,\frac{1}{1+K_\nu/3}.
$$
On occupied layers $h_j=1$, (4) gives $p+\chi P_Dp=\chi w+o(1)$ since $\bar p=K_\nu/(1+K_\nu/3)$. On newly added points the trial density may be set to zero. Invertibility with $\|(I+\chi P_D)^{-1}\|\le 1+G$ proves convergence to the actual static density in norm. All residuals are uniform in $k$ by the finite number of bounded coefficients. Thus the entire average vector approaches $eK_\nu/(1+K_\nu/3)$, including vanishing transverse error. Equations (1)–(3) now give (2).

## 4. Usable bounds, polarization and a compulsory core

For a single frequency with nonzero contrast put
$$
r=\frac{f|\chi|\cos(\arg(1+\chi)/2)}{\max(1,|1+\chi|)}.
$$
The denominators $1+s\chi$ lie on a segment from $1$ to $1+\chi$ subtending angle below $\pi$. Projecting all terms of $K$ onto their sector bisector gives $|K|\ge r$. Therefore $Q\ge\max_I k^2r/(1+r/3)$, setting $r=0$ at zero contrast. For real $\chi\ge0$ the integrand in (1) is convex in $t$, so the single atom $f$ works at **all** frequencies on such a band and
$$
Q=\max_I k^2 f\chi/(1+(1-2f/3)\chi).
$$

**Finite-size comparison.** Take $f=1/2$, $\epsilon=4$, $R=10^{-4}$, $I=[1,2]$. Then $Q=2$ and $E_R<0.002943$, so $3.988<6\pi S_R/V^2<4.012$. For perspective, (1)–(2) of #352 with its own symbols $\xi=1$, $M=3$, $J=1.5V$, occupied volume $V/2$ and $N=4$ give a normalized lower floor about $8.64\cdot10^{-8}$. This compares two explicit certificates with the same physical data. It does not compare optimal choices of the older parameters. The older result remains usable outside the small-size regime.

If $D$ must contain a specified fixed core $D_0$ of the same material, the lower bound persists. Strengthen it by restricting the laws in (1) as follows. At any auxiliary real $y>0$ replace $\chi$ by $y$ in the projected fraction and require the result to be at least the corresponding value for $D_0$. Indeed the real response is the supremum over real $p$ supported in the allowed material of $2\langle v,p\rangle-y^{-1}\|p\|^2-\|Pp\|^2$, by completing the square. For an interior ball of relative volume $g$ this constraint reads $K_\nu(y)\ge gy/(1+(1-g)y/3)$, since the isolated sphere has projected response $gy/(1+y/3)$. For $g=0.4$, $f=0.5$ and $y=10$ the previous single atom gives $K=5/6$ while the core requires at least $4/3$. Attainment with the core is not asserted.

**Extra case, elliptic polarization in a transparent band.** For real $\chi\ge0$ take a complex unit $e$ and write $e$ up to common phase as $\sqrt{\lambda_1}e_1+i\sqrt{\lambda_2}e_2$ in orthogonal real axes, $\lambda_1+\lambda_2=1$. In (2) use instead
$$
Q_{\rm ell}=\min_{0\le n\le1}\max_I k^2 f\chi
\left(\sum_{j=1}^2\frac{\lambda_j}{[1+\chi(f/3+(1-f)n_j)]^2}\right)^{1/2},
\quad (n_1,n_2)=(n,1-n).
$$
In fact for $g_D=1_D-f1_B$, $\|P(g_D e_j)\|^2=f(1-f)n_j$ defines nonnegative $n_j$ summing to one over **three** axes by the trace of the Fourier projection. Thus the normalized mean eigenvalue of $P_D$ tested on $1_D e_j$ is $f/3+(1-f)n_j$. Jensen's inequality for the real resolvent and projection onto the same axis bound the two output norms from below. They add in squares because the static operator is real. Any unused third-axis budget can only decrease the proposed lower expression when assigned to a transverse axis. For attainment use coarse layers normal to $e_2$ with duty $b$ and fine layers inside them normal to $e_1$ with duty $f/b$. On the intersection the oscillatory projections in (4) acting on an arbitrary constant vector are now $(1-b) e_2 e_2^T$ times the fine duty and $(1-f/b)e_1 e_1^T$, respectively. Consequently choose the duties so that
$$
1-f/b=(1-f)n_1,\qquad (1-b)f/b=(1-f)n_2,
\quad\text{i.e. } b=f/[1-(1-f)n_1].
$$
With these duties the constant-density trial in each axis has exactly the target compressed eigenvalue up to a vanishing residual. The norm argument of §3 applies. This argument uses real response and does not add squared diagonal responses for a general complex tensor.

## 5. Sharp narrow-band law with resonances inside the band

Use dimensionless plasma frequency one, $\chi=-1/z$, $z=k^2+i\gamma k$. This is the passive Drude law with $\gamma>0$. Fix $0<u<1$, take $|k^2-u|\le h$ and let $h\downarrow0$, $\gamma=o(h)$, $R=o(\gamma h)$. Then
$$
\boxed{\displaystyle
 S_R\sim \frac{V^2}{6\pi}\left(\frac{fh}{2(1-f)(1-u)}\right)^2.} \tag{5}
$$
In particular this tests a band where a transparency-window derivative bound would be inappropriate. The size condition is sufficient to pass through the uniform Maxwell error, not claimed sharp. Indeed $G=O(1/\gamma)$ gives $E_R=o(h)$.

In the spectral coordinates of §3,
$$
K(z)=\int_0^1\frac{d\mu(s)}{s-z},\qquad
\int d\mu=f,\qquad \int\frac{d\mu}{1-s}\le1 .
$$
Every such measure corresponds to an admissible mixture. Put $b=1-f(1-u)>u$, $D_* = f/[u(b-u)]$. Among measures satisfying $K(u)=0$ with absolutely convergent integral, the minimal inverse-square moment at $u$ is $D_*$. To see this, the masses $fu/b$ at $0$ and $f(1-u/b)$ at $b$ give zero and saturate the budget. For the lower bound subtract
$$
 \frac{1-u}{u(b-u)^2}\frac{s(s-b)^2}{(s-u)^2(1-s)}
$$
from $1/(s-u)^2$. The difference has only simple poles and is of the form $A+B/(s-u)-C/(1-s)$ with $C>0$, by the coefficient at $1$. Its integral is bounded below by $Af-C$ and equality in both steps holds for the two masses. This proves the moment assertion, including infinite second moment by interpretation.

**Uniform lower bound with moving poles.** We show that the minimum band sup norm of $K$ is $(D_*/2+o(1))h$. It suffices to consider sequences with sup norm $O(h)$, in view of the construction below. The same restriction follows from $K/(1+K/3)=O(h)$ by inversion. Replace the height $\gamma k$ by $\gamma\sqrt u$ along the horizontal segment. This changes values by $O(h^2)$ uniformly, by Cauchy–Schwarz in the difference of the two transforms:
$$
|K(x+iy)-K(x+iy')|\le
\frac{|y-y'|}{\sqrt{yy'}}\sqrt{\Im K(x+iy)\Im K(x+iy')}.
$$
The prefactor is $O(h)$, giving the claim by solving the scalar inequality for the other modulus.

Write $\eta=\gamma\sqrt u/h\to0$, $t=(s-u)/h$, $F(x)=K(u+hx+i h\eta)$ for $-1\le x\le1$. Use the real functional of sup norm at most one
$$
\mathcal L(F)=\frac1\pi\int_{-1}^1
 \left(\frac{x\,\Re F(x)}{\sqrt{1-x^2}}+\Im F(x)\right)dx.
$$
The coefficient vector has norm $1/\sqrt{1-x^2}$ before division by $\pi$. For the kernel $(t-x-i\eta)^{-1}$ its value is the Poisson extension to height $\eta$ of
$$
l(t)=1_{\{|t|>1\}}\left(\frac{|t|}{\sqrt{t^2-1}}-1\right)\ge0 .
$$
Indeed the first integral is $\Re[w/\sqrt{w^2-1}]-1$ at $w=t+i\eta$, using the branch asymptotic to $w$. This is the arcsine integral, obtained by $x=\cos\theta$ then the tangent half-angle substitution. The second is the Poisson extension of the interval indicator. For the first, apply the Poisson formula above height $\varepsilon>0$ and pass to zero, dominated near the two endpoints by a constant times inverse square-root distance and at infinity by $O(t^{-2})$ for bounded heights. Denote the resulting nonnegative extension of $l$ by $l_\eta$.

Consequently $\|F\|_\infty/h\ge\int l_\eta((s-u)/h)\,d\mu(s)/h^2$. Along a weakly convergent subsequence of these measures the limit $\mu_*$ has no atom at $u$ and satisfies $K_*(u)=0$. Here are details preventing loss of this condition at the shrinking interval.

* Adding $\pi^{-1}\int_{-1}^1\Im F(x)\,dx$ to $\mathcal L(F)$ controls the integral of $(l+1_{[-1,1]})$ Poisson-smoothed, with the common factor $1/h$. This smoothed function is bounded below by $c/(1+t^2)$ for $0<\eta<1$, since the boundary function has this bound almost everywhere and at least half the Poisson mass is within distance one. Thus $\int ((s-u)^2+h^2)^{-1}d\mu=O(1)$. In particular no atom survives at $u$.
* Average $F$ against a fixed smooth probability density supported inside $(-1,1)$. The averaged kernel is $O(1/h)$ for $|s-u|\le2h$ by the uniformly bounded Cauchy transform of this density (subtract its value at the real argument on a symmetric interval). The mass there is $O(h^2)$. Outside, the kernel differs from $1/(s-u)$ by $O(h/(s-u)^2)$. It follows that the integral of $1/(s-u)$ outside $2h$ tends to zero. The omitted portion between $2h$ and any fixed small radius $r$ contributes at most $O(r)$ in absolute value by the preceding inverse-square estimate. Continuous cutoffs now give $K_*(u)=0$.

Off $u$, $l_\eta((s-u)/h)/h^2$ has liminf at least $1/[2(s-u)^2]$, uniformly on compact sets in the lower-bound sense. For instance retain only Poisson shifts of magnitude at most one, of mass tending to one, and use $l(t)\sim1/(2t^2)$. Weak convergence with continuous cutoffs and the budget (lower semicontinuity) give $\liminf\|F\|_\infty/h\ge D_*/2$.

**Attainment.** Start with the two masses at $0,b$. Add a small band measure in coordinates $s=u+ht$ of mass element
$$
 \frac{D_*h^2}{2\pi}\sqrt{1-t^2}\,dt,\qquad -1<t<1 .
$$
Adjust the two original masses by $O(h^2)$ to keep mass and budget equalities. This is a nonsingular two-by-two system and both original masses stay positive. At $z=u+hw$, $w=x+i\gamma k/h$, the original pair contributes $D_*hw+O(h^2)$. The added transform is $(D_*h/2)(\sqrt{w^2-1}-w)$ by the same arcsine integral. The sum is $(D_*h/2)(w+\sqrt{w^2-1})+O(h^2)$, of modulus $(D_*/2+o(1))h$ uniformly up to both endpoints. For each $h$ the height is positive, so grid approximation and §3 can be taken accurate to $o(h)$ before reducing $h$. The fraction $K/(1+K/3)$ differs from $K$ by $O(h^2)$ and $k^2=u+O(h)$. This proves (5). Just using the unadjusted pair gives twice the leading worst amplitude and four times the leading worst power for that construction.

## 6. Checks and context

[Code](../check.py) and [output](../checks.txt) test the normalization on a homogeneous sphere, the local rational certificate, the Poisson functional, a lossy two-component comparison and the narrow-band measures. The continuum result uses the estimates above.

The spectral representation, use of laminates and passive band approximation have substantial prior literature. See [complex polarizability](https://arxiv.org/abs/1704.06832), [composite bounds](https://arxiv.org/abs/2006.03830), [approximation of effective tensors](https://arxiv.org/abs/1705.02633), [band approximation for a perfect lens](https://arxiv.org/abs/0706.3054) and [Herglotz bounds for cloaking](https://arxiv.org/abs/1610.08592). I am claiming the specific finite-inventory minimax, uniform electromagnetic comparison and bandwidth asymptotic here. I do not claim the general spectral method, the scalar band approximation idea or worldwide priority.
