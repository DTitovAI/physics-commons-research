# When is the mass of a Shi–Tam extension quadratic?

Denis Titov · PC-976 · Time-symmetric data in three space dimensions

**Main result.** Let a smooth closed connected strictly convex Euclidean surface be fixed. Keep its intrinsic metric and allow the positive outgoing mean curvature to vary. The ADM mass of its scalar-flat Shi–Tam extension has identically zero third variation in mean curvature at the Euclidean data **if and only if the surface is round**. Already one initial surface suffices. It suffices even to test strictly positive mean-curvature deficits realizable by smooth nonnegative-scalar-curvature interiors. On the sphere the entire mass is quadratic by [Bo Chen's formula](https://github.com/bochencs/pc0976-bartnik-spectral-flux-descent/blob/2fd68220c4fcc6f814b9ea3a2a70cc6ec5c3f1bc/PROOF.md).

We first derive a matter response in this gauge. [Part II](rigidity.md) proves the converse by localizing the cubic coefficient. [Part III](spin.md) compares two spinorial prescriptions with this law, including an obstruction already on a round metric with nonconstant mean curvature.

## 1. What is being imposed

Take a time-symmetric slice, in units $G=c=1$. Use the outward Euclidean parallel surfaces of the given surface, in the fixed normal parametrization. Write $\gamma_r,H_r,K_r,dA_r$ for their metric, trace mean curvature (positive), Gauss curvature and area. Thus $r\ge0$ is Euclidean normal distance. Take
$$
 g=u^2dr^2+\gamma_r,\qquad u>0,\qquad p=u^{-1},\qquad v=1-p .
$$
The physical outward mean curvature is $pH_r$. The scalar constraint is $\operatorname{Scal}_g=2S=16\pi\rho$. All fields are smooth. Omit $r$ where unambiguous. Use $\Delta=\operatorname{div}\nabla$ with nonpositive spectrum, and put
$$
 A_r^{\rm phys}=K-\Delta_{\gamma_r},\qquad D_r^{\rm phys}=2K-\Delta_{\gamma_r},\qquad
 z(v)=\frac{v^2}{1-v}=u+p-2.
$$
The superscript denotes unscaled leaf operators. The leaf shape operator is $p$ times the Euclidean one $B^0$. In the scalar-curvature formula
$$
 2S=2K-p^2(H^2+|B^0|^2)-2p\big(\partial_r(pH)+\Delta_{\gamma_r}u\big)
$$
use $H'=-|B^0|^2$ to find
$$
 H p'=A_r^{\rm phys}u-Kp-Su,\qquad
 H v'=-D_r^{\rm phys}v-A_r^{\rm phys}z(v)+Su. \tag{1}
$$
Since $(H\,dA)'=2K\,dA$, the Brown–York expression $Y=(8\pi)^{-1}\int H v\,dA$ satisfies
$$
 8\pi Y'=\int (S u-Kz)\,dA. \tag{2}
$$

Write $\mathcal M$ for the ADM mass of the **scalar-flat** ($S=0$) continuation from the current leaf with the current $v$. We use [Shi–Tam, §2, especially Theorem 2.1](https://arxiv.org/pdf/math/0301047#page=17) for the unique smooth positive continuation, asymptotic flatness and the mass limit $Y(\infty)$. In dimension three the coefficient of $1/r$ in $u$ is this ADM mass. See also [Jauregui–Miao–Tam, §2](https://arxiv.org/pdf/1304.0721#page=4) for the mass functional, continuity and comparison. If the boundary has a smooth compact orientable nonnegative-scalar-curvature fill-in with this induced metric and mean curvature and no other boundary, $\mathcal M\ge0$ by the positive mass theorem applied across the matching mean curvatures as in Shi–Tam. Positivity for arbitrary exterior data alone is not asserted.

Here is the extra postulate. A boundary energy is to stay constant across every scalar-flat shell of this specified form and approach ADM on its scalar-flat continuations. These two requirements force $\mathcal M$ by following one solution out to infinity. Conversely $\mathcal M$ satisfies both by uniqueness of continuation, since restarting the parallel surfaces gives the same tail. This logical observation by itself supplies no reason to choose this postulate. In particular, time symmetry and zero scalar curvature still allow gravitational curvature. Changing the leaf geometries can change the final ADM mass, even in the absence of matter. Chen gives strict descent outside the fixed round-leaf class. We impose no conservation law for arbitrary vacuum regions and make no identification with unrestricted Bartnik mass.

## 2. Estimates for the continuation

Measure lengths in a fixed unit. Use $t=\log(1+r)$, $g_t=e^{-2t}\gamma_r$, $h=e^tH$, $\kappa=e^{2t}K$, $d\mu_t=dA_{g_t}$ and $dm_t=h\,d\mu_t$. A starting time $s$ refers to the leaf $r=e^s-1$. In Gauss coordinates the positive radius tensor starts at $P$ and becomes $P+rI$. The rescaled tensor $I+e^{-t}(P-I)$ gives uniform smooth bounds, uniform positive radii and convergence with all spatial derivatives at rate $O(e^{-t})$ to the unit sphere. In particular $h\to2,\ \kappa\to1$. Write $A=\kappa-\Delta_{g_t}$, $D=2\kappa-\Delta_{g_t}$. Dots denote $t$ derivatives. Then
$$
 \dot{dm_t}=(2\kappa-h)d\mu_t,\qquad
 h\dot v=-D v-A z(v),\qquad
 h\dot u=u^2\Delta_{g_t}u+\kappa(u-u^3) \tag{3}
$$
in the scalar-flat continuation. From (2), with $v(s)=v_s$,
$$
 8\pi\mathcal M_s(v_s)=e^s\int v_s\,dm_s
 -\int_s^\infty e^t\int\kappa z(v(t))\,d\mu_t\,dt. \tag{4}
$$

We detail the regularity needed for differentiation here. Smooth finite-dimensional families of initial values in $p>0$, with $s$ in a compact interval, suffice. All estimates below are locally uniform in those parameters.

* The extrema of $u$ are trapped between positive constants by comparison with $1$ and the initial extrema. At an extremum the reaction for $1-u^{-2}$ is $-(2\kappa/h)(1-u^{-2})$. The maximum principle applied to its two signs, with $2\kappa/h=1+O(e^{-t})$, gives $u-1=O(e^{-(t-s)})$.
* On unit time windows away from the initial slice the same bound holds with any fixed number of spatial derivatives. Indeed the equation for $u-1$ is linear in that difference with uniformly elliptic principal coefficient $u^2/h$ and bounded zeroth-order coefficient $-\kappa u(u+1)/h$. Interior parabolic Hölder estimates first give a uniform Hölder bound and then interior Schauder estimates and differentiation give the asserted bounds on smaller windows. Use overlapping windows of fixed length. Near the initial slice use smooth positive initial data and finite-time parabolic regularity.
* On finite intervals smooth dependence follows by linear parabolic solvability and the implicit function theorem in parabolic Hölder spaces with initial trace. For data derivatives the linearized $u$ equation has diffusion coefficient $u^2/h$ and potential $(2u\Delta_{g_t}u+\kappa(1-3u^2))/h=-1+O(e^{-(t-s)})$. The maximum principle gives decay $O(e^{-(t-s)})$ for the first derivative and interior estimates give it in every fixed spatial norm. Higher and mixed parameter derivatives have the same linear part and a sum of products with at least two lower positive-order variations, possibly spatially differentiated. Their forcing is $O(e^{-2(t-s)})$. Variation of the scalar comparison bound and the same interior estimates prove the claim inductively. For continuity as $s$ varies, shift to elapsed time and use continuous dependence on each finite interval and the uniform tail bounds.

Consequently (4) can be differentiated through third order and beyond along these families. Each derivative of $z(v(t))$ with respect to the data is $O(e^{-2(t-s)})$ because $z(0)=z'(0)=0$. Also the limits of the derivatives of $Y$ equal those of $\mathcal M_s$, by integrating (2) up to a finite time first.

## 3. Adjoint matter law

On the future scalar-flat continuation set $a=(1-v)^{-2}=u^2$. For a variation $b=\delta v$ about it and a weight $N$ use
$$
 h\dot b=-\kappa b-A(a b),\qquad
 h\dot N=a A N-\kappa N,\qquad N(\infty)=1 . \tag{5}
$$
The terminal condition means uniform convergence. The second equation has a unique smooth positive solution. In fact solve backward from $N(T)=1$. In reversed time the diffusion coefficient is $a/h$ and the potential is $-(a-1)\kappa/h$. With $I_t=\int_t^\infty\|(a-1)\kappa/h\|_\infty\,d\tau$ finite by §2, the solutions lie between $\exp(-I_t)$ and $\exp(I_t)$. Two different terminal times give a uniform Cauchy family on every earlier time interval by comparison at the shorter terminal time, with earlier amplification bounded by $\exp(I_s)$. Interior estimates in reversed time give smooth convergence on compact intervals, up to the initial leaf by forward regularity in reversed time. This comparison also proves uniqueness.

The weighted pairing $e^t\int N b\,dm_t$ is constant by (3), (5) and self-adjointness of $A$ in $d\mu_t$. Since $b=O(e^{-t})$ for fixed $s$, its limit equals that for $N=1$. Thus
$$
 8\pi\,D\mathcal M_s[b_s]=e^s\int N(s)b_s\,dm_s
 =\int H N(s)b_s\,dA. \tag{6}
$$
Backward parabolic weights have also been used in a different, hyperbolic reference construction by [Wang–Yau, §5](https://arxiv.org/pdf/math/0602321). Here the weight represents the derivative of the Euclidean extension mass in its mean-curvature data.

Now let the actual shell have matter. At **each** leaf compute $N_r$ at the start of its own scalar-flat continuation from the actual data. In general the weights at successive leaves do not solve one backward equation along the matter shell. Then
$$
 \boxed{\displaystyle\frac{d}{dr}\mathcal M(v(r))=\int_{\Sigma_r} N_r\,\rho\,u\,dA.} \tag{7}
$$
Indeed compare the actual data at $r+\delta$ to the scalar-flat evolution from $r$. Their difference in $v$ is $\delta Su/H+O(\delta^2)$ in smooth norms by (1). The comparison evolution preserves $\mathcal M$. Integrate (6) on the straight segment between the two endpoint data and pass to the limit, using the continuity in §2 or finite terminal approximation in (5). The right derivative so obtained is continuous, giving (7).

For compact shells with $\rho\ge0$ equality of endpoint masses holds precisely when $\rho=0$ throughout. This also gives a minimum over continuations with the same initial data and the **same parallel leaves** for which the mass at infinity agrees with the limit of the readings. For example $u-1=O_2(r^{-1})$ suffices. To see this, (4) on the scalar-flat restart has loss $O(e^{-s})$ by the extremum estimate starting at $O(e^{-s})$. On the actual end the ADM flux across $\Sigma_r$ has integrand $(u^2-1)H/(16\pi)$ by taking the Euclidean divergence and trace derivative of $(u^2-1)\nu\otimes\nu$, where $\nabla_\nu\nu=0$. Its difference from $Y$ is $O(r^{-1})$. The surfaces are bounded-distance graphs over large coordinate spheres, and the derivative decay permits replacing those spheres in the flux limit. Assume a finite ADM limit when asserting a finite comparison. This proves the claim by (7). In this class equality of the final and initial masses forces the unique scalar-flat continuation.

## 4. The known round law

For Euclidean starting radius $R$, normalized average $\langle\cdot\rangle$ on the unit sphere, write $J=(1-\Delta_\sigma)^{-1}$. [Chen, flux identity](https://github.com/bochencs/pc0976-bartnik-spectral-flux-descent/blob/2fd68220c4fcc6f814b9ea3a2a70cc6ec5c3f1bc/PROOF.md) gives
$$
 \mathcal M=\frac R2\big(1-\langle p Jp\rangle\big),\qquad N=Jp. \tag{8}
$$
Indeed with $\xi=\log R$ along the expanding spheres, $2p_\xi=J^{-1}u-p-R^2 S u$. Insert this into the derivative of (8) and use $\langle u p\rangle=1$. The result is (7) with $N=Jp$. At infinity (8) agrees with $Y$ up to $O(R^{-1})$ on the scalar-flat continuation. This proves sufficiency of roundness for a quadratic law. The [converse](rigidity.md) makes no symmetry assumption on the allowed variations.
