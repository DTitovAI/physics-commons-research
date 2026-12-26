# A sharp resolution count on the Maxwell-null stress sector

## 1. Statement and assumptions

This is a **conditional partial result** for the interaction test in [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/), a block of [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/). The question answered here is quantitative: how large can a space of compact probes be if **every linear combination** must have a detectable trace signal compared with its stress-test norm? A count of independent smearings at a given resolution is not a count of particles or distinct mass levels.

[Submission 6837](https://github.com/OpenRSI-Foundation/physics-commons/issues/6837) proved [stability for each fixed finite test space](https://github.com/DTitovAI/physics-commons-research/blob/268b7ab46615cc05cd6df8f8c7a9cb7118e28f80/pc-141-ym-d15-stress-packets/5-stability.md). Its positive constant and the required scale could depend on the space. Here we give matching upper and lower rates on a fixed box, allowing the dimension to grow with resolution, under the same separated trace estimate.

Let $\Omega$ be a bounded open rectangular box with closure in $t>0$ in four Euclidean dimensions. Write $Rx=(-t,\mathbf x)$ for $x=(t,\mathbf x)$. Take smooth complex vector tests supported compactly in $\Omega$, and let
$$
 (Kv)_{ij}=\tfrac12(\partial_i v_j+\partial_j v_i)-\tfrac14\delta_{ij}\operatorname{div}v,
 \qquad h_v=\operatorname{div}v,\qquad \|Kv\|=\|Kv\|_{L^2(\Omega)}
$$
using the full Frobenius sum. Complete the range in this norm to a Hilbert space $\mathcal H$. On these tests the free Maxwell translation stress has zero separated reflected form by conservation and tracelessness. Only this direction of the free classification is needed.

Define the dimensionless, positive leading form
$$
 Q(Kv,Kw)=\frac1{16}\int_{\Omega^2}\frac{\overline{h_v(x)}\,h_w(y)}{|Rx-y|^8}\,dx\,dy.
$$
For a compact Hermitian form $F$ on $\mathcal H$ let $N_F(\epsilon)$ count its eigenvalues strictly above $\epsilon>0$ with multiplicities. Equivalently it is the maximum dimension on which the form strictly exceeds $\epsilon$ times squared norm for every nonzero vector. The same count is obtained on smooth tests by finite-dimensional approximation.

**Theorem 1 (no field-theory assumption).** As $\epsilon\downarrow0$,
$$
 N_Q(\epsilon)=\Theta_\Omega\left(\log^4(1/\epsilon)\right).
 \tag{1}
$$
Equivalently the positive eigenvalues in decreasing order are between $c e^{-C j^{1/4}}$ and $C e^{-c j^{1/4}}$. There are smooth, disjointly supported, unit-norm traceless tests realizing the lower rate on their entire span. The leading kernel has an exact zero sector from $h_v=0$. Zero modes do not enter (1).

**Theorem 2 (one matched hierarchy).** Use one family on one phase, with the same stress normalization and center at all scales. Assume a symmetric conserved stress on separated supports and the following uniform estimate for its connected trace correlation, with $\theta=T_{ii}$, $u=u(r)>0$ tending to zero and $a>0$ constant:
$$
 P_r(Rx,y)=r^8\langle\theta(rRx)\theta(ry)\rangle_c
          =a u^4 |Rx-y|^{-8}+O_{\bar\Omega}(u^5).
 \tag{2}
$$
The error is in supremum norm on the indicated separated compact set. A fixed center may be added to both arguments. These are explicit inputs, as in the [kernel analysis for 6837](https://github.com/DTitovAI/physics-commons-research/blob/268b7ab46615cc05cd6df8f8c7a9cb7118e28f80/pc-141-ym-d15-stress-packets/1-inputs.md). They are not established here for a physical Wilson limit.

Let $B_r$ be the Hermitian part of the reflected connected stress form with the same factor $r^8$ and the reflection on both indices at the first point. On $\mathcal H$ set $F_r=B_r/(a u^4)$. Then for sufficiently small $r$,
$$
 \|F_r-Q\|_{\rm op}\le C_0 u,\qquad
 N_{F_r}(\epsilon)=\Theta\left(\log^4(1/\epsilon)\right)
 \quad (2C_0u\le\epsilon\le\epsilon_0)
 \tag{3}
$$
for fixed sufficiently small $\epsilon_0$, uniformly on that range. In particular, for any fixed $0<\gamma<1$, the largest dimension certified at the unscaled threshold $a u^{4+\gamma}$ is of order $\log^4(1/u)$. If $u(r)\sqrt{2b\log(1/r)}\to1$ for $b>0$, that is of order $(\log\log(1/r))^4$. The growing subspaces are inside a fixed shape box. In physical coordinates the box scales with $r$.

## 2. Operator norm and the upper rate

Integration by parts without boundary terms gives
$$
 \|Kv\|^2=\tfrac12\|\nabla v\|^2+\tfrac14\|h_v\|^2
 \ \ge\ \tfrac34\|h_v\|^2 .
$$
The inequality follows by Fourier transformation after extension by zero. Thus $D:Kv\mapsto h_v$ extends with norm at most $2/\sqrt3$. In particular $K$ is injective on the original test vectors. A bounded scalar kernel $P$ yields a compact form $D^* P D/16$ (where $P$ acts by integration), of norm at most $|\Omega|\|P\|_\infty/12$.

In the first slot the reflected tensor test is $R\overline{Kv(x)}R^t$, at $Rx$. It equals the traceless symmetrized gradient of the reflected vector. Integrating the gradient in each slot against conserved stress removes it, leaving the product of the two $-1/4$ trace factors. There are no coincident points. Thus the operator for $B_r$ on this space is the Hermitian part of $D^* P_r D/16$ with reflection already in $P_r$. This proves the norm estimate in (3) even for tests varying with $r$. Entrywise bounds on a growing matrix alone would not suffice.

The squared distance $s=|Rx-y|^2$ ranges in $[A,B]$ with $0<A<B<\infty$. Truncate
$$
 s^{-4}=B^{-4}\sum_{k\ge0}\binom{k+3}{3}(1-s/B)^k
$$
at degree $m$. The tail is at most $C e^{-c m}$ uniformly by $1-A/B<1$. The polynomial kernel has rank at most $\binom{2m+4}{4}$ by collecting monomials in the four coordinates of $y$. Composition with $D,D^*$ does not raise the rank. This proves the upper bound by taking $m$ proportional to $\log(1/\epsilon)$. Analytic-kernel upper estimates are also available in [Volkov, Theorem 1.3](https://arxiv.org/abs/2309.00153). A sharp example somewhere in that regularity class does not supply the lower estimate for this particular reflected kernel on divergences.

## 3. The cone and a quantitative time-polynomial bound

With no Fourier normalizing factors in the following integral one has, for $s>0$,
$$
 (s^2+|\mathbf z|^2)^{-4}=
 \frac{1}{1536\pi}\int_{E>|\mathbf p|} e^{-sE+i\mathbf p\cdot\mathbf z}
                  (E^2-|\mathbf p|^2)^2\,d^3\mathbf p\,dE . \tag{4}
$$
Indeed first replace $i\mathbf z$ with a real vector $\mathbf w$ of norm less than $s$. An ordinary Lorentz boost on the forward cone, of determinant one, reduces the time parameter to $\sqrt{s^2-|\mathbf w|^2}$ with zero spatial parameter. The radial integral at fixed $E$ gives $32\pi E^7/105$ and the Laplace integral contributes $7!$. Continue along the complex line in the direction of $\mathbf z$, justified by absolute convergence when $|\operatorname{Re}\mathbf w|<s$. Thus $Q$ is the integral of squared transforms of $h_v$ against the positive measure in (4) divided by 16. The transform is $\int e^{-Et+i\mathbf p\cdot\mathbf x}h_v(t,\mathbf x)\,dt\,d^3\mathbf x$. In particular a time derivative of a compact test gives the factor $E$. This also proves strict positivity for nonzero $h_v$ by uniqueness of the entire transform on a real open set in these variables.

Here is a bound for the worst cancellation in the time direction. Set $a_0=1/1024$, $I=[a_0,2a_0]\subset[e^{-7},e^{-6}]$. For every complex polynomial $p(z)=\sum_{j=0}^{n-1}c_j z^j$,
$$
 \int_I |p(z)|^2 dz\ \ge\
 \frac{a_0}{n^2\,4104^{2(n-1)}}\sum_j |c_j|^2 . \tag{5}
$$
To see this, the shifted Legendre basis $L_k(z)=P_k(2(z-a_0)/a_0-1)$ has squared norms $a_0/(2k+1)$. Its coefficient $\ell^1$ norms are at most $4104^k$ by expanding
$$
 L_k(z)=\sum_{j=0}^k(-1)^{k-j}\binom{k}{j}\binom{k+j}{j}(z/a_0-1)^j.
$$
The formula and orthogonality follow by differentiating $w^k(w-1)^k/k!$ $k$ times at $w=z/a_0-1$ and integrating by parts. For the bound use $\binom{k+j}j\le4^k$ and the binomial sum $4^k(2+1/a_0)^k$. Cauchy–Schwarz on the expansion in the normalized basis proves (5) since $\sum_{k<n}(2k+1)=n^2$.

## 4. Four-dimensional grid giving the lower rate

Choose a closed cube of side $\ell>0$ in $\Omega$, with smallest time $t_*>0$. Subdivide into $n^4$ cells of side $h=\ell/n$. Take a nonnegative nonzero smooth bump $\phi$ compactly supported in the ball of radius $1/16$ about the origin and normalize it so that $\|K(e_0\phi)\|=1$, with $e_0$ the time unit vector. For each cell center $b_j=b_0+hj$, $j\in\{0,\ldots,n-1\}^4$, set
$$
 v_j(x)=e_0 h^{-1}\phi((x-b_j)/h).
$$
Then $K v_j$ are orthonormal by scaling and disjoint supports. For $v=\sum c_j v_j$, the divergence transform in Section 3 equals
$$
 E h^3 \widehat\phi(hE,h\mathbf p)\,e^{-E b_{0,t}+i\mathbf p\cdot\mathbf b_0}
 \sum_j c_j e^{-hE j_0} e^{ih\mathbf p\cdot\mathbf j},
$$
where the hat uses the same Laplace–Fourier convention. Restrict to
$$
 6\le q=hE\le7,\qquad \boldsymbol\xi=h\mathbf p\in[-\pi,\pi]^3 .
$$
This is strictly timelike, $q^2-|\boldsymbol\xi|^2\ge36-3\pi^2>0$. The real part of the bump transform is bounded below by
$e^{-7/16}\cos(\sqrt3\pi/16)\int\phi>0$. Also $e^{-2E b_{0,t}}\ge e^{-14(t_*+\ell)n/\ell}$. In the squared integral, $E^2h^6$ supplies a factor of order $h^4$, the factor $(E^2-|\mathbf p|^2)^2$ one of order $h^{-4}$ and the volume element $h^{-4}$. We obtain
$$
 Q(Kv,Kv)\ge c h^{-4}e^{-C n}
 \int_6^7\int_{[-\pi,\pi]^3}\left|\sum_j c_j e^{-qj_0}e^{i\boldsymbol\xi\cdot\mathbf j}\right|^2d^3\boldsymbol\xi\,dq .
$$
The spatial integrals diagonalize every spatial grid index. In each remaining time polynomial use $z=e^{-q}$ and restrict $dz/z$ to $I$, where it dominates $dz$. By (5) and $h=\ell/n$, adjusting constants,
$$
 Q(Kv,Kv)\ge c_1 e^{-C_1 n}\sum_j |c_j|^2
             = c_1 e^{-C_1 n}\|Kv\|^2. \tag{6}
$$
This is uniform over the entire $n^4$-dimensional span. Take $n=\lfloor\log(1/\epsilon)/(2C_1)\rfloor$ for sufficiently small $\epsilon$. Then the right side exceeds $\epsilon\|Kv\|^2$ for every nonzero vector in the span. This proves the lower bound and finishes (1). Taking $n=\lceil j^{1/4}\rceil$ in (6), and using the polynomial approximation ranks in Section 2, gives the equivalent eigenvalue statements.

## 5. Transfer, sharpness of the interpretation and scope

By the variational characterization,
$$
 N_Q(\epsilon+C_0u)\ \le\ N_{F_r}(\epsilon)\
 \le\ N_Q(\epsilon-C_0u)
$$
whenever $\epsilon>C_0u$. On the range of (3) the two arguments are within fixed factors of $\epsilon$, proving the claimed two-sided count. One may use the actual test spaces from (6) with the larger threshold. The constants need not be numerically favorable. No spectral gap at zero is assumed for the compact operator. On any selected space where $Q\ge\epsilon$ in quadratic-form units, the relative error is at most $C_0u/\epsilon$.

There is also robustness to optimizing over any **fixed** finite subspace of order-one tests. For this add the hypotheses of a uniformly positive lower bound $\mu$ for the Hermitian form on that subspace in the unscaled stress norm and a mixed bound
$|B_r(m,Kv)|\le C u^4\|m\|\|Kv\|$. For example the latter follows from the separated uniform mixed stress-trace estimate in [6837, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/268b7ab46615cc05cd6df8f8c7a9cb7118e28f80/pc-141-ym-d15-stress-packets/5-stability.md) by one integration by parts and the norm bound in Section 2. Minimizing $B_r(m+Kv,m+Kv)$ in $m$ subtracts a positive form of norm at most $C^2u^8/\mu$ in the unscaled units, by completing the square. After division by $a u^4$ this is $O(u^4)$, so (3) still holds with adjusted constants. We make no such uniform claim for an unrestricted growing complement.

The lower rate uses the full-dimensional timelike measure, not a mass shell. The time translation and the three spatial translations all contribute. In the terminology of [Neeb and Ólafsson](https://arxiv.org/abs/1206.2039) reflection positivity leads to a cone transform. Equation (4) and its constants were proved directly. [Volkov's general sharpness construction](https://arxiv.org/abs/2309.00153) permits the kernel to vary. The point of (6) is sharpness for the **specified** kernel, with divergence sources, unit stress norm and compact supports.

[6714](https://github.com/OpenRSI-Foundation/physics-commons/issues/6714) and [7320](https://github.com/OpenRSI-Foundation/physics-commons/issues/7320) study other interaction and field-identification tests, including Ward obstructions. The probes here are trace-free parts of gradients. Conservation kills the full symmetrized gradient. Subtracting its trace is what permits a signal on the interacting hierarchy. No coincident-point extension is used.

If a positive reflected Hilbert reconstruction with centered fields is supplied, a positive Gram subspace yields that many independent centered vectors at that scale. This gives no multiplicity claim about energies, no compatible basis across scales, and no density claim in the full Hilbert space. We neither construct the matched phase nor establish (2) on a Wilson trajectory. The remaining field identification, the full YM-D15 block and the mass gap remain open. [Exact finite checks](check.py) accompany the proof.
