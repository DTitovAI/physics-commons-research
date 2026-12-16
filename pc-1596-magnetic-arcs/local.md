# A local rigidity theorem and the high-frequency limit

Use [the two chord actions and the index argument](geometry.md). All lengths are in units of the unperturbed disk radius. For nearby curves translate and rescale to write the boundary as
$$
          (1+u(\theta))e^{i\theta},\qquad
          \widehat u_0=\widehat u_1=\widehat u_{-1}=0 .             \tag{3}
$$
This normalization exists locally by the implicit function theorem. At the circle changing scale and center changes the constant and two first real harmonics by an invertible diagonal map up to normalizations. For a converging sequence the parameters tend to their disk values and the radial functions still converge smoothly. Let $\rho$ be the Larmor radius in these units, so the $r$ in the chord action is now $\rho$.

**Theorem B.** There is a finite set of algebraic numbers $E$ in
$(\sin(\pi/10),1/2)$ such that at every $\rho_*$ in this interval outside $E$, a neighborhood of the disk and $\rho_*$ in the smooth topology admits no noncircular totally integrable table. The radius may vary within this neighborhood. The assertion uses a finite exact computation in [the algebraic step](jets.md).

**Theorem C.** Fix any $\rho_*\in(0,1/2)$ and integer $Q\ge7$ such that $\sin(\pi/Q)<\rho_*$. For any hypothetical sequence of noncircular totally integrable tables converging smoothly to the disk with $\rho\to\rho_*$, the normalized deformations $u/\|u\|_{C^0}$ have subsequential smooth limits, and every such limit has only modes
$$
                         2\le |m|< Q/2 .                             \tag{4}
$$
In particular there is local rigidity without exceptional parameters in the class with rotational symmetry of order $m\ge Q/2$. For this corollary normalize about the center of symmetry. Such centers converge to the disk center, for instance by the centroid. Theorem C is unconditional on the entire indicated interval for each $Q$. It does not assert that all the surviving modes can occur.

## 1. Uniform reduction at periods q

Work on a compact interval of $\rho$ inside $(\sin(\pi/Q),1/2)$. Use every $q\ge Q$ and both choices of sign. At the disk, the regular one-turn polygon has angular step $\delta=2\pi/q$. Write the polar angles of the consecutive vertices as $\theta+j\delta+h_j$. We use either of these reductions of the sum of the $q$ edge actions.

* Fix $h_0=h_q=0$ and solve the $q-1$ interior stationarity equations.
* Require $\sum_{j=0}^{q-1} h_j=0$, $h_q=h_0$, and solve the projection of the cyclic gradient onto this same zero-mean subspace.

At zero deformation the Hessian is $L_\sigma''$ times the cycle Laplacian with the indicated restrictions. Formula (2) gives $|L_\sigma''|\asymp q^{-1}$, since $D$ stays positive uniformly and $c-D$ is bounded below. The least nonzero Laplacian eigenvalue in either restriction is bounded below by a constant times $q^{-2}$, from the sine or Fourier basis. Both inverses thus have Euclidean norm $O(q^3)$.

Here and below, for each fixed Taylor order $k\ge2$ there are constants $A,C$ (increased finitely many times as necessary) for which the reductions exist when $\|u\|_{C^{k+3}}\le C^{-1}q^{-A}$, and the derivatives required through order $k+1$ in $u$ are bounded by $Cq^A$. We detail the uniformity.

1. In a ball of size a sufficiently small constant times $1/q$ in shifts and deformation, chord lengths lie between $c_1/q$ and $c_2/q$ and are bounded away from $2\rho$. In fact variations of angle, radial value and the endpoints are Lipschitz there. For the finitely many smallest $q$ use the strict initial gap to $2\rho$. Fixed-order derivatives of (1) in these variables cost only powers of $q$, since differentiation of a Euclidean norm away from zero costs powers of inverse chord length. Evaluation of a radial function and its derivatives uses the displayed norm. Sums, projections, and passing between the maximum and Euclidean norms cost only powers of $q$.
2. The physical arcs persist on a possibly smaller inverse-power ball. At the disk the normal speeds on the two branches are bounded below by a constant times $1/q$ (use $\sin(t+\alpha)$ and $\sin(\alpha-t)$). Directions depend on chord direction and $\alpha$ with at most polynomial losses, so inward and outward signs persist. There can be no intervening extra boundary intersection. For a center $O$ of a Larmor circle the squared distance to $O$ along the boundary has positive second arclength derivative wherever the distance is at most $\rho$, since that derivative is at least $2(1-\rho\|\kappa\|_\infty)>0$. Two components of the distance sublevel would furnish two distinct normal representations of $O$ within the tubular radius. Thus the two transverse intersections delimit the interior arc. This uses the strong-field hypothesis, which also holds on a small smooth neighborhood of the disk for this compact interval.
3. For either projected equation $G=0$ use the iteration $h\mapsto h-H_0^{-1}G$ with the disk Hessian. If a bound on the first two derivatives of $G$ is $C_0q^b$ with $b\ge1$, choose a shift ball of radius $c_0q^{-b-4}$ and a deformation ball of radius $c_0' q^{-2b-8}$, shrinking constants as needed. The derivative of the iteration in $h$ has norm at most $1/2$ and the displacement at zero is at most half the radius. This gives the solution and local uniqueness. The inverse at the solution has norm at most twice the initial inverse bound. Differentiating the equations recursively through order $k+1$ gives polynomial losses, as does one angular derivative when needed. The $C^{k+3}$ assumption covers differentiation of the gradient. One may shrink the deformation ball by further powers so that both solutions fit inside each other's uniqueness neighborhoods after changing the angular base, and all mixed derivatives stay nonzero.

If the table is foliated, the first reduced action is constant by Section 2 of [geometry.md](geometry.md). Hence all its paths are periodic, with vanishing full cyclic gradient. Replacing $\theta$ by the mean of the angles with $j\delta$ removed is a continuous degree-one map of circles and is onto. The recentered shifts are in the second reduction by uniqueness. Thus for every $\theta$ the mean cyclic gradient of the second solution is zero. This argument avoids any assumption that a degree-one invariant leaf must itself consist of periodic points.

## 2. The necessary equations

Let $F_q^\sigma(u)$ be the Fourier coefficient at frequency $q$ of the mean cyclic gradient of the second solution, divided by $2iqB_\sigma$ at the disk. We use $\widehat f_n=(2\pi)^{-1}\int f(\theta)e^{-in\theta}\,d\theta$. The mean gradient is the derivative in $\theta$ of the stationary action per edge, because the sum of shift variations vanishes. Consequently
$$
 F_q^\sigma(u)=\widehat u_q+
   \sum_{d=2}^k T_{q,d}^\sigma(u,\ldots,u)
           +O(Cq^A\|u\|_{C^{k+3}}^{k+1})=0 .                    \tag{5}
$$
The linear coefficient follows by differentiating the action on the unperturbed polygon, obtaining $2B_\sigma q^{-1}\sum_j u(\theta+j\delta)$ before angular differentiation. Evaluating each multilinear map costs at most $Cq^A$ times the product of the norms. By rotation covariance its complexification on Fourier inputs vanishes unless their signed frequencies sum to $q$. Equation (5) is required only when the smallness condition of Section 1 holds.

## 3. Why the unused high modes cannot dominate

Use a hypothetical sequence as in Theorem C, with (3), and suppress the sequence index. All fixed smooth norms tend to zero. The following argument applies for each fixed $K\ge Q$, with $k=K$, $L=K+3$. Split $u=p+v$ at frequency $K$, with $p$ containing $|j|\le K$. Put
$$
 t=\max\big\{ \max_{2\le j\le K}|\widehat u_j|^{1/j},
                        \ \|v\|_{C^L}^{1/(K+1/2)}\big\}.
$$
Then $t>0$ tends to zero and $\|u\|_{C^L}=O(t^2)$. Apply (5) to $K<q\le t^{-b}$ with $b>0$ small. Choose $b$ so that $b(A+L+2)<1/4$, which in particular permits the smallness test. Terms with only $p$ cost $O(q^A t^{K+1})$ in total, since the absolute input indices sum to at least $q$ and the number of inputs is bounded. Terms of degree at least two involving $v$ cost $O(q^A t^{K+1/2+2})$. The Taylor remainder costs $O(q^A t^{2K+2})$. Hence
$$
 \sum_{K<|q|\le t^{-b}} |q|^L|\widehat u_q|
   \le C' t^{K+1-b(A+L+1)}=o(t^{K+1/2}).
$$
For $|q|>t^{-b}$ use $\|u\|_{C^M}=O(1)$, taking fixed $M$ with $b(M-L-1)>K+1$. The remaining sum is $O(t^{b(M-L-1)})$. Absolute summation of differentiated series gives $\|v\|_{C^L}=o(t^{K+1/2})$. Thus a low mode attains the maximum. After taking a subsequence
$$
             \widehat u_j/t^j\to c_j\quad(2\le j\le K),\qquad
             \max_j |c_j|=1.                                      \tag{6}
$$
Divide (5) for $Q\le q\le K$ by $t^q$. The terms involving $v$ or the remainder vanish. Surviving terms have absolute weight $q$ and signed weight $q$, so involve only **positive** modes. We obtain two triangular equations prescribing $c_q$ from $c_2,\ldots,c_{q-1}$, at the limiting parameter $\rho_*$. For Theorem B use $Q=10$, $K=20$. [The exact rank calculation](jets.md) forces all $c_j$ to vanish except possibly at finitely many algebraic radii. This contradicts (6). A sequence argument suffices since the smooth topology is metrizable.

## 4. Exception-free second-order test

For clarity we also use the same tail argument without weighting the low modes individually. Fix any integer $L\ge5$ and any $K\ge Q$. Set $t=\max\{\max_{2\le j\le K}|\widehat u_j|,\|v\|_{C^L}\}$. With Taylor order two, now all nonlinear terms are $O(q^A t^2)$. With the same small cutoff exponent the high tail has norm $o(t)$ in $C^L$, and (5) at fixed $Q\le q\le K$ gives $\widehat u_q=O(t^2)$. In particular $t$ is comparable to $\|u\|_{C^0}$ since a low coefficient realizes it. This works at every fixed $L$, so diagonal extraction gives smooth convergence after division by $\|u\|_{C^0}$ to a real trigonometric polynomial of sup norm one, of degree at most $Q-1$.

Let $m$ be its largest positive frequency. If $2m\ge Q$, take $q=2m$ and subtract the two normalized equations (5). Divide by $\|u\|_{C^0}^2$. Only the pair $(m,m)$ can contribute. Here is that coefficient directly. Use (2) at $a=1$ and the complex radial input $e^{im\theta}$, alternating at successive vertices. The direct second-order term of the action per edge at frequency $2m$ is
$$
 \frac{\sigma D c^2}{\rho s}-\frac{sc}{\rho}.
$$
Indeed squared chord length becomes $4s^2+4c^2 u_j^2$ and the two-radius product is $1-u_j^2$. The mixed first-order gradient is $2imB_\sigma u_j$ because the two neighboring values agree and their step terms cancel. The Hessian eigenvalue is $4L_\sigma''$. Eliminating the angular shift therefore adds
$m^2 B_\sigma^2/(2L_\sigma'')=-\sigma m^2sD/\rho$ to the coefficient, using a bilinear, not Hermitian, Taylor expansion. Divide the resulting action coefficient by $2B_\sigma$ to obtain (5)'s quadratic coefficient. The plus-minus difference is
$$
           \frac{Dc(1-m^2 s^2)}{s^2(1-\rho^2)}\ne0 .
$$
Here $s=\sin(\pi/(2m))>1/m$ for $m\ge2$. This rules out the nonzero limiting $m$ coefficient and proves (4).
