# A noncommuting magnet and a test for genuine propagation

## 1. Easy-axis exchange at fixed anisotropy

For each nearest-neighbor edge use
$$
 p_{ij}=(1-Z_i Z_j)/2,\qquad
 t_{ij}=|01\rangle\langle10|+|10\rangle\langle01|
       =(X_iX_j+Y_iY_j)/2 .
$$
Here $X,Y,Z$ are Pauli matrices. Take the easy-axis ferromagnet
$$
 H_0=J\sum_{\langle i,j\rangle}(p_{ij}-q\,t_{ij}),
 \qquad 0< q<1 \quad\text{fixed}.
$$
Every disagreeing bond can move the interface by one exchange. The diagonal is $J b(S)$ and the sum of the magnitudes off the diagonal is $q J b(S)$. The two aligned ground phases are exchanged by the spin flip. A configuration with an interior of ones pinned against distant zeros pays at least $(1-q)J$ times the minimum separating edge count, by the quadratic-form comparison. For a cube of side $a$ in a larger surrounding cube, the $a^{d-1}$ disjoint straight lines through one face already force that order of separating edges. An aligned product droplet gives the matching upper order. Also any state supported on strings with a minority volume $v$ pays at least $c_d(1-q)J v^{(d-1)/d}$ by (3). The excitation gap above the two-dimensional ground space is uniformly positive. The constants need not be uniform at the isotropic endpoint.

For instance take $V=-h\sum_i n_i-g\sum_i X_i$ with $h>0$, $0<|g|\le h$ and $n_i=(1-Z_i)/2$. Its budget is $\epsilon=h+|g|$. The energy-density bias of the two product phases is $h$. To see that dressing does not cancel the bias, apply the construction from either end. Relative to its aligned string the probability of a wrong spin in the dressed state is $O(\eta^2)$ since $Q_i(1)\psi=0$ and $\|Q_i(1)-n_i\|\le C\eta$ in the corresponding basis. Hence the density of disagreeing bonds is $O(\eta^2)$, so the reference energy density is $O(J\eta^2)$ and the transverse expectation per site is $O(\eta)$. The dressed energy-density difference is $h+O(J\eta^2)$. Thus this is a biased example with actual spin-changing tunneling terms, not an estimate based on exact conservation of the prepared magnetization.

## 2. A number-changing reference as well

Add a fixed term to the **unperturbed** Hamiltonian,
$$
 -J u \sum_i p_{i-e_1,i+e_1} X_i,\qquad u\ge0,\quad q+2u<1 ,
$$
where $e_1$ is a lattice unit vector. Each enabled flip has one disagreeing bond in the two-step segment. Each such bond is charged at most twice. Thus (1) holds with $\theta=q+2u$, the same product phases and the same cost comparison with that $\theta$. For $u>0$ there is no excitation-number conservation even in $H_0$. All conclusions above hold, including for arbitrary perturbations of bounded strength and fixed range in the [theorem](clusters.md). For example $q=1/2,u=1/8$ are allowed independently of the bias.

## 3. Excluding a commuting representation

Both examples with $q>0$ admit no decomposition as sums of mutually commuting terms of uniformly bounded range, even after blocking a bounded number of sites or applying a bounded-depth circuit of bounded range. Otherwise a time-evolved single-site operator would have support in a time-independent neighborhood of fixed radius. All factors disjoint from the original operator could be cancelled before conjugation, with bounded extra enlargement for any circuit and blocking.

Choose sites $x,y$ at arbitrarily large finite distance $r$ along an axis in a sufficiently large torus. Consider
$$
 \langle\{y\}|\,\exp(-itH_0) X_x \exp(itH_0)\,\Omega\rangle
 =\langle\{y\}|\,\exp(-itH_0)|\{x\}\rangle .
$$
There is a path of at most $r$ off-diagonal steps between these two basis vectors via exchange. Let $m$ be the shortest such length including any enabled number-changing steps. In the coefficient at order $m$, no diagonal step can occur, and every contributing matrix-element product has the same sign $(-1)^m$ before the common time factor. Consequently this analytic function is not identically zero. The fixed-support consequence of commutation would make it zero for every $t$ once $r$ is large enough. This contradiction uses actual propagation in the phase variable itself.

## 4. How far the statement extends

A bounded-depth local unitary conjugation of the entire reference family also gives examples with entangled phase vectors. Pull the perturbation and observables back through the circuit, which increases the range and the local strength by fixed factors only, and push the dressing forward. The time bound persists. This is an exact finite-depth extension. A general gapped path supplies quasi-local tails and cannot simply replace that circuit in the volume-weighted estimate.

[Theorem 10 and Corollary 25 of Yin, Surace and Lucas](https://arxiv.org/abs/2408.05261) cover a commuting reference class, including commuting frustration-free generalizations. Their more general metastability theorem has different lifetime scales. Moving a fixed nonzero exchange into the perturbation of a commuting model leaves a nonvanishing perturbation budget as the bias tends to zero. Here the fixed exchange is in the inverse (4)–(5), and only the added perturbation pays the volume factor. We do not infer (1) from a thermodynamic surface tension. In particular a generic fixed transverse field present already at coexistence is not covered by these examples.
