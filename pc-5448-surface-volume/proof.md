# Surface-order volume deficits for the unbounded Bargmann–Fock excursion component

Denis Titov · Independent researcher · [PC-5448](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5448)

Candidate proof for independent review

## The result

Write $B_R=[-R,R]^d$, $d\ge3$. Let $F$ be the centred stationary real Gaussian field with covariance $\exp(-|x-y|^2/2)$. Set $C_t$ equal to the unique unbounded component of $\{F\le t\}$ at a fixed supercritical parameter $t>t_c$, and $\theta(t)=\mathbb P(0\in C_t)$. For every $0<\epsilon<\theta(t)$ we obtain constants $C,c>0$ such that for every sufficiently large real $R$,
$$
 e^{-C R^{d-1}}\ \le\
 \mathbb P\{|C_t\cap B_R|<(\theta(t)-\epsilon)|B_R|\}
 \ \le\ e^{-cR^{d-1}}. \tag{1}
$$
Here $|\cdot|$ is volume for Euclidean sets and cardinality for finite sets. This includes $t=0$ since $t_c<0$ in these dimensions by [Duminil-Copin, Rivera, Rodriguez and Vanneuville](https://arxiv.org/abs/2108.08008), after changing the level sign. There is no assertion of a limiting surface tension.

The upper bound in (1) is the question. It is useful to compare the lower bound first. Cover $\partial B_R$ by $O(R^{d-1})$ translates of a closed unit cube. The probability that $F\ge t+1$ throughout one cube is strictly positive. Indeed its regression coefficient on the value at the centre is strictly positive with positive minimum, and the independent continuous residual has almost surely finite supremum in absolute value. The events on the cubes are positively associated. For clarity, approximate each event on finite nets, interpolate between independent Gaussian vectors on the cubes and the actual joint vector by increasing the cross covariances linearly, and differentiate the expected product of smooth nonnegative coordinatewise increasing cutoffs. Each cross term is nonnegative by Gaussian integration by parts. Regularization by independent noise handles singular covariance, and then monotone approximation and continuity give the assertion. On the intersection no unbounded component can reach the interior.

We prove the other inequality by building blocks at one sufficiently large **fixed** scale. Their connections will be certified using only field values in a slightly larger box, with the same auxiliary randomness for all blocks. Long-range errors must be controlled for arbitrarily many blocks at once.

## 1. Inputs and choice of levels

By symmetry work with the upper excursion $\{G\ge -v\}$ of a standard Bargmann–Fock field. We use the following two facts.

* Severo, [Sharp phase transition for Gaussian percolation in all dimensions](https://doi.org/10.5802/ahl.141), Theorem 1.2, equation (1.6), gives for every $v>t_c$
$$
 \mathbb P\{B_a\text{ misses the unbounded excursion at }v\}
 \le e^{-c_v a^{d-1}}\qquad(a\ge 2).
 \tag{2}
$$
The convolution kernel $q(x)=(2/\pi)^{d/4}e^{-|x|^2}$ satisfies that theorem's positivity, symmetry, regularity and decay assumptions and $q*q(x)=e^{-|x|^2/2}$.
* Severo, [Uniqueness of unbounded component for level sets of smooth Gaussian fields](https://arxiv.org/abs/2208.04340), gives uniqueness at each fixed level here.

Only the hitting estimate (2) is needed from sharpness. It does not by itself give a density estimate. We do not assume decay of the probability of a large finite arm at every supercritical parameter.

Choose $t_c<v<s<t$ with $\theta(v)>\theta(t)-\epsilon/8$. Here is the justification for the choice. At any fixed parameter the level is almost surely regular. In a compact box, on bounding the first two derivatives by an arbitrary fixed constant, a critical point on the level entails a grid point at mesh $r$ with value within $O(r^2)$ and gradient within $O(r)$ of zero after subtracting the level. The joint density is bounded, so the union bound tends to zero. Exhaust the space and let the derivative bound increase. The field is smooth by its Gaussian convolution representation. At a regular level any two strict interior points of the same component can be joined in its interior, by boundary charts and path connectedness of a connected manifold with boundary. Use uniqueness simultaneously at $t$, a fixed $v_0\in(t_c,t)$ and a sequence increasing from $v_0$ to $t$. If the origin belongs to the unbounded component at $t$, it is almost surely a strict interior point. Connect it in the strict interior to a point of the unbounded component at $v_0$. The compact connecting path works for a level strictly below $t$ and above $v_0$. This proves continuity from below. At the chosen $v$, the fraction occupied in an expanding cube tends in probability to $\theta(v)$ by stationarity and ergodicity. Equivalently, the covariance of the two translated membership indicators tends to zero, since the field is a factor of white noise and bounded observables can be approximated in $L^2$ by functions of noise in bounded regions. Integrate the covariance over the cube twice.

## 2. A coupling with independent chances to open short passages

Let $n$ be a large even integer, $h=\lceil(\log n)^{3/4}\rceil$, $L=nh$ and $k=\lceil(2d+4)\log_2 L\rceil$. Partition the noise space into unit cubes $Q_i=i+[0,1)^d$, $i\in\mathbb Z^d$. Split real white noise $W$ orthogonally into the normalized constant coordinates $X_i=W(Q_i)$, independent standard normals, and the residual $W^\perp$. Write $G=q*W$. Choose $\delta>0$ and $b>0$ with $s+\delta\|q\|_1+b<t$.

With $\Phi$ the standard normal CDF take independent marks $H_{ij}$, $1\le j\le k$, independent also of $W$, with
$$
 \mathbb P(H_{ij}\le x)=\left(\frac{\Phi(x)}{\Phi(x+\delta)}\right)^{1/k}.
$$
This is a CDF. The ratio is increasing by strict log concavity of $\Phi$ (equivalently $\varphi(x)/\Phi(x)$ is decreasing, since $x\Phi(x)+\varphi(x)>0$ for the normal density $\varphi$). Its limits are zero and one, by the Gaussian tail ratio. Put
$$
 Y_i=\max(X_i-\delta,H_{i1},\ldots,H_{ik}).
$$
The $Y_i$ are independent standard normals by multiplication of CDFs. Therefore $\widetilde W=W^\perp+\sum_iY_i1_{Q_i}$ is again white noise. The target field is $U=q*\widetilde W$, of the law of $-F$. This changes no target marginal. For all real $x$,
$$
 \mathbb P(H_{ij}>x)\ \ge\ k^{-1}(1-\Phi(x)/\Phi(x+\delta))
 \ \ge\ c k^{-1} e^{-C (x_+)^2}. \tag{3}
$$
For $x\ge0$ use the integral of $\varphi$ on $[x,x+\delta]$, and for $x<0$ use monotonicity.

Cut $q$ smoothly to $q_L$ by multiplying by a fixed rescaled smooth cutoff in $[0,1]$ equal to one on $B_{L/2}$ and supported in $B_L$. Use $G_L=q_L*W$, $U_L=q_L*\widetilde W$. Positivity gives
$$
 U_L(x)\ge G_L(x)-\delta\|q\|_1+
 \sum_i (Y_i-X_i+\delta)\int_{Q_i} q_L(x-z)\,dz . \tag{4}
$$
Every increment in the sum is nonnegative. For $x\in\overline Q_i$ the indicated coefficient for $i$ is at least a fixed $a>0$, uniformly for large $L$. Thus the base set $\{G_L\ge-s\}$ is in $\{U_L\ge-t+b\}$. In addition declare the entire closed unit cube open in round $j$ if
$$
 H_{ij} \ge X_i-\delta+a^{-1}(1+|t|+b+\delta\|q\|_1+\sup_{\overline Q_i}|G_L|).
$$
This also certifies $U_L\ge-t+b$ there. Given $W$ the declarations are independent over sites and rounds. By (3) the probability that every cube in any one finite list $I$ of distinct sites is declared open in a fresh round is at least
$$
 \exp\{-|I|\log k-C\sum_{i\in I} w_i\},\qquad
 w_i=1+X_i^2+\sup_{\overline Q_i}|G_L|^2. \tag{5}
$$
Constants may depend on the fixed levels and dimension. The same bound holds conditionally on prior rounds if the list is selected before the fresh marks are read. No conditioning on $U$ has been made.

## 3. Costs on paths and the omitted tail

We record a simultaneous bound. For any finite set $I$ of distinct unit cubes,
$$
 \mathbb E\exp(c\sum_{i\in I} w_i)\le e^{C|I|}. \tag{6}
$$
For either $Z=U-U_L$ or $G-G_L$ the same bound holds with $w_i$ replaced by $e^{c_0 L^2}\sup_{\overline Q_i}|Z|^2$ for some $c_0>0$. It also holds for the first derivatives of $G$ without that exponential factor.

Indeed, by ordinary Sobolev embedding on a unit cube the sum of squared suprema is bounded by a constant times a sum of squared $L^2$ norms of derivatives up to an integer order $m>d/2$ over the union of the cubes. This Gaussian Hilbert-space vector has covariance of trace $O(|I|)$ by the $L^2$ kernel bounds. Its covariance operator norm is bounded independently of $I$ by Young's inequality on the full space using the $L^1$ norms of the derivative kernels. Adding the $X_i$ uses an orthogonal projection, also bounded. For a tail use the Gaussian decay of all required derivative norms of $q-q_L$ in both $L^1$ and $L^2$ after multiplication by $e^{c_0 L^2/2}$ with small enough $c_0$. The Gaussian square exponential moment follows by diagonalization and $-\log(1-u)\le 2u$ for $0\le u\le1/2$. Each assertion uses a single white-noise law at a time.

Use the aligned mesh of closed $h$-cubes, called tiles. In a tile $D$ consider the unit cubes of the tile and its face neighbours. Any two points there can be joined within their union by a face path of at most $C_d h$ unit cubes, with the two points in the end closures. For all ordered pairs of these unit cubes fix such simple paths. Call $D$ costly if any fixed path has sum of $w_i$ exceeding $A h$. There are only $O(h^{2d})$ choices per tile. For any $m$ tiles with disjoint enlarged interiors the probability all are costly is at most $e^{-c h m}$ for a sufficiently large fixed $A$. Indeed choose the witnessing paths, apply (6) to the union of their unit sites and take a union bound. Shared faces do not repeat a unit site.

Write star adjacency for touching tiles, including corners. With probability tending to one, in a box of side $O(L)$ every star-connected set of at least $\sqrt n$ tiles has fewer than half costly tiles. Otherwise for a set of size $m$ select at least $c_d m$ separated costly tiles by residue classes or greedy packing. There are at most $C n^d C_d^m$ such connected sets, by a walk around a spanning tree, and at most $2^m$ choices of the subset. Sum the preceding exponential estimate. This is a base-noise event. In particular we do not require every short path in the box to have moderate cost.

[Continue to the interface, merger and volume bounds](blocks.md).
