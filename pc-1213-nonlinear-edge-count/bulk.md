# A power-resolved bulk test for nonlinear arrays

Denis Titov · Independent researcher

This is a partial answer to [PC-1213](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1213). We give two correspondences for infinite conservative arrays. The pump result counts localized modes over a circle of **static** settings. The chiral result gives modes at a fixed setting. Existence and robustness refer to stationary solutions at a prescribed total power. Nothing here proves that a physical time sweep follows a branch or that a particular solution is dynamically stable.

## 1. Evolution and bulk condition

Use a chain of finite-dimensional complex cells over $\mathbb Z$, with a left and a right bulk joined across a finite region, or a half-chain $j\ge0$ with a right bulk. The Hilbert norm is the square root of total power. For a setting $\theta\in S^1$ (omit it for a static array), let
$$
 i\partial_t z=\omega z+F_\theta(z),\qquad
 F_\theta(z)=A_\theta z+N_\theta(z),\qquad
 \operatorname{Im}\langle z,F_\theta(z)\rangle=0.                 \tag{1}
$$
Here $\omega$ is a fixed real carrier frequency, $A=A^*$, and both terms have fixed finite range. Each output cell is a smooth function of its input window and the setting, with all derivatives uniformly bounded on bounded windows, including across sites. Smoothness of nonlinear maps is real smoothness. The nonlinearities commute with global phase rotations, vanish at zero and have zero derivative there. The tails agree outside a finite core with the corresponding ends of two whole-line laws, whose linear operators $A_\pm$ obey $\|A_\pm v\|\ge g\|v\|$ for some $g>0$ at all settings. We allow arbitrary bounded disorder subject to these conditions. For deformations use a common range and uniform estimates with smooth dependence on the deformation parameter.

Window estimates give a smooth Hilbert-space vector field. Indeed each input increment in a multilinear derivative can be bounded in the sup norm by its Hilbert norm except for one factor summed in square, with bounded overlap. Taylor remainders obey the same estimates. Hence the locally Lipschitz flow exists uniquely for all times by conservation of power and uniform bounds on balls. The modes sought have $z(t)=r e^{-i\omega t}u$ with $\|u\|=1$ and $0<r\le R$. Count their rays, with the setting included for pumps. Put
$$
 G_{\theta,r}(u)=A_\theta u+N_\theta(ru)/r,\qquad G_{\theta,0}(u)=A_\theta u .   \tag{2}
$$
The quotient is smooth through zero by integration of the derivative.

**Bulk exclusion up to power $R^2$.** Translate the local coefficients by any sequence of centers tending out an actual end. Take any two-sided local limit, allowing the settings to converge. The limit equation
$$
                     F_\infty(z)=0,\qquad z\in\ell^2(\mathbb Z)
$$
must have no solution with $0<\|z\|\le R$. For a parameter family include joint limits. Smooth local limits exist along subsequences by diagonal compactness on window balls. Each limiting linear operator inherits the gap by testing finitely supported vectors. For the static chiral theorem only exclusion on the indicated sublattice is needed.

This hypothesis is about the nonlinear **bulk**. It makes no reference to boundary modes, their number, or their regularity. For instance $\operatorname{Re}\langle A_\infty z,F_\infty(z)\rangle\ge c\|z\|^2$ with $c>0$ suffices. There need be no bound on the nonlinear derivative relative to the gap. See [examples.md](examples.md) for a large-coupling family and what can fail in the presence of bulk solitons.

### Compactness lemma

The joined $A$ is Fredholm. Cutting an invertible whole-line band operator into two compressions changes it by finite rank. Both pieces are therefore Fredholm, as is a finite-core modification of the required sum. On a half-chain the same reasoning uses just one piece.

Suppose $\|u_j\|=1$, $r_j\in[0,R]$, and $G_{\theta_j,r_j}(u_j)\to0$ in norm. Pass to converging parameters. The tail sup norms must go uniformly to zero as the core grows. Otherwise recenter at escaping cells with amplitude at least $\epsilon>0$. Diagonal extraction gives a local coefficient limit and a vector $v$ with $\|v\|\le1$ and nonzero central cell. The equations pass to the limit one cell at a time. At $r=0$ this contradicts the linear gap. At $r>0$ it gives the forbidden solution $rv$.

Quadratic vanishing now bounds the $\ell^2$ norm of the tail of $N( r_j u_j)/r_j$ by a constant times $R$ times the sup norm on the range-enlarged tail. Thus the nonlinear terms are precompact. By norm continuity the images under the limiting Fredholm operator are precompact. Its kernel is finite dimensional and it is bounded below on the orthogonal complement of that kernel. This gives norm precompactness of the original sequence. The proof works uniformly along the deformations above and with additional norm-continuous compact linear terms (their images along the sequence are precompact and vanish in escaping windows). It works on a single sublattice with the corresponding Fredholm block. In general $N$ is **not** a compact map on a ball.

The exclusion is open within the stated class in the topology of uniform local $C^1$ convergence on a ball containing radius $R$, with fixed range. Otherwise take violating solutions of limiting laws of perturbations tending to zero. Normalize by their radii. For the original smooth family the normalized nonlinear term has norm bounded by $C R\|u\|_\infty$, and the perturbation contributes $o(1)$ by the derivative bound at all windows and vanishing at zero. The linear gap forces a cell of size bounded away from zero. Recenter there. Even if these new centers drift in the limiting chains, a diagonal choice of the original translates realizes the same limit far out the same end (approximate each prescribed finite window before recentering). The preceding contradiction applies. Small perturbations preserving the symmetries can therefore be joined by short interpolations for which the hypotheses persist.

### Localization

The normalized zero set has uniform exponential tails. For any one limiting joined $A$ there is a finite cell projection $P_L$ and a bound
$$
                \|v\|\le C(\|Av\|+\|P_L v\|).
$$
Indeed choose $P_L$ bounded below on the finite-dimensional kernel and use the complementary lower bound. The estimate persists in a norm neighborhood, so a finite cover gives common constants. At a zero write $N(ru)/r=D_u u$ by integrating $DN$ along the segment. This real-linear band operator is uniformly bounded and has arbitrarily small output-tail norm for large cores, by the uniform sup-tail estimate and $DN(0)=0$. Multiply the equation by the bounded weights $W_j=\exp(\alpha\min(|j|,M))$. For a bounded band operator $B$ of range $h$, $\|[W,B]W^{-1}\|\le C_h\|B\|(e^{\alpha h}-1)$, by summing diagonals. This also holds for real-linear blocks. Apply the estimate to $Wu$ and insert
$$
                  AWu=-D_u Wu+[A+D_u,W]u .
$$
Enlarge the core to absorb the small tail and then take $\alpha>0$ small enough to absorb the commutator. The finite core terms are bounded independently of $M$. Letting $M$ increase gives $\sum_j e^{2\alpha|j|}\|u_j\|^2\le C'$.

## 2. A whole-line integer in real space

For each full bulk use the right cut $Q=1_{j\ge0}$, $P=1_{(-\infty,0)}(A)$ and $K=[\dot P,P]$, where the dot is differentiation around the oriented setting loop. Define
$$
                 J(A)=-\int_{S^1}\operatorname{Tr}\big(P[Q,K]\big)\,d\theta.    \tag{3}
$$
This uses no translation symmetry. We prove $J(A)=\operatorname{sf}(QAQ|_{Q\mathcal H})$, with upward crossings positive. Here spectral flow counts crossings through zero with signs and multiplicity, by local finite spectral windows in the general case. We use its usual homotopy invariance for loops and additivity, as in [Waterstraat, §2](https://arxiv.org/abs/1406.3760).

The commutator $[Q,A]$ is finite rank. The resolvent contour formula for $P$ therefore gives trace-class $[Q,P]$ and $[Q,\dot P]$ with trace-norm continuity (differentiate the resolvents and the finite boundary block). The same holds for $[Q,K]$. Let $W'=KW$, $W(0)=I$. This is unitary transport with $P=WP_0W^*$ since $[K,P]=\dot P$. On the fixed range of $P_0$ put $C=P_0W^*QWP_0$. Then
$$
 C'=P_0W^*[Q,K]WP_0,\qquad
 \operatorname{Tr}(C_T-C_0)=\int_0^T\operatorname{Tr}(P[Q,K])\,d\theta .
$$
The endpoints are unitarily equivalent since $W(T)$ commutes with $P_0$. Also $C-C^2$ is trace class by the cut commutator. Thus the spectrum in $(0,1)$ is discrete with finite multiplicities.

For clarity, the flow of $C$ upward across any $c\in(0,1)$ outside the endpoint spectrum is $\operatorname{Tr}(C_T-C_0)$. Partition the path into arcs with a common higher threshold $b\in(c,1)$ off the spectrum on each arc, allowing different $b$ on different arcs. The projection above $b$ is trace-norm differentiable in differences, by the contour formula. Its derivative is off-diagonal relative to that projection and has trace zero. Changes in the projection on $[c,1]$ thus have trace equal to the changes in the finite ranks on $[c,b)$, precisely the flow. At both endpoints $C-1_{[c,1]}(C)$ is trace class by comparison with $C-C^2$. These remainders have the same trace. This proves the formula without assigning a trace to either infinite occupied space.

Flatten the whole-line $A$ to $I-2P$ by the straight gapped homotopy. Its cut stays Fredholm since the off-cut blocks are compact, and the flow of the compressed loop is unchanged. For $0<\lambda<1$, the compressed projections $QPQ$ on $Q\mathcal H$ and $PQP$ on $P\mathcal H$ have the same eigenvalue multiplicities by the two products of $QP$ with its adjoint. The latter family is transported to $C$. The downward flow of $QPQ$ through $1/2$ is the upward flow of the flattened cut operator through zero. Moving the threshold inside $(0,1)$ preserves loop flow, so the endpoint exception for $c$ causes no restriction. This proves (3), including the sign.

Finite-core changes preserve loop flow by linear interpolation. The complementary cut of a bulk has the opposite flow since their sum is a compact perturbation of a gapped loop. Consequently
$$
       \operatorname{sf}(A_{\rm joined})=J(A_+)-J(A_-),                 \tag{4}
$$
with left term omitted for the open end. The index is unchanged by translating the cut by a finite distance, also seen by adding a finite-dimensional loop of zero net flow.

With Fourier convention $A(k)=\sum_m A_m e^{ikm}$ for $(Av)_j=\sum_m A_m v_{j-m}$ in a periodic bulk, the cut trace is $\sum_m m\,\operatorname{tr}(P_{-m}K_m)$. Indeed the cut indicators differ on a signed length $m$. Smooth symbols justify absolute convergence. Using $\partial_k K=[\partial_k\dot P,P]+[\dot P,\partial_k P]$ gives
$$
          J=\frac{1}{2\pi i}\int \operatorname{tr}P[\partial_k P,\dot P]\,dk\,d\theta.
$$
Thus the low-power integer reduces to the ordinary first Chern number in this orientation. The [nonlinear count](modes.md) explains why this bulk computation still has predictive content at prescribed finite power.
