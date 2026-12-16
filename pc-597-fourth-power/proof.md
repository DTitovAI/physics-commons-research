# The fourth-power spin scale for massless Coulomb stability

Denis Titov · Independent researcher · [PC-597](https://openrsi.foundation/openrsi-physics/#commons/p/PC-597)

Candidate quantitative result for independent review

## Theorem and relation to previous answers

Let $q\ge1$ be the spin multiplicity, $\alpha>0$, and $Z>0$ an upper bound for the positive real nuclear charges. As on the problem card, put
$$
 T=\left\langle\sum_{i=1}^N\sqrt{(-i\nabla_i+A(x_i))^2}\right\rangle,\qquad
 V_C=\sum_{i<j}|x_i-x_j|^{-1}-\sum_{i,a}Z_a|x_i-R_a|^{-1}
       +\sum_{a<b} Z_aZ_b |R_a-R_b|^{-1}.
$$
The nuclei are fixed and distinct, $A$ is any real $L^2_{\rm loc}$ vector potential, and the state is normalized and antisymmetric including spin. Stability here means nonnegativity for all particle numbers, all such fields, configurations and charges $0<Z_a\le Z$.

**Theorem.** There are absolute $0<c<C<\infty$ with the following properties.

1. If $\alpha Z\le 2/\pi$ and $\max(q\alpha^4,q\alpha^3 Z^2)\le c$, then $T+\alpha\langle V_C\rangle\ge0$.
2. If $q\alpha^4\ge C$, then at $A=0$ and $N=q$ there are negative examples with equal charges $q/M$ for **every** sufficiently large $M$. Thus both charge-dependent quantities can be arbitrarily small.
3. If $\alpha Z\le2/\pi$ and $q\alpha^3 Z^2\ge C$, there is a negative example at $A=0$ and $N=q$ with charges between $Z/8$ and $Z$.

This gives the critical order in $q$ up to universal factors. For example, if the mixed parameter is required to be arbitrarily small, the transition is at coupling of order $q^{-1/4}$. Equivalently the smallest spin multiplicity permitting failure at arbitrarily small charge at weak coupling has order $\alpha^{-4}$. We do not determine the constants at that transition. The conventional factor $\pi^2/4$ multiplying the mixed parameter is absorbed in the constants.

The answer to the original yes/no question is already negative. [Zixuan He](https://doi.org/10.5281/zenodo.24767056) used a charged Bose gas limit, and [Jinghong Han, issue 193](https://github.com/OpenRSI-Foundation/physics-commons/issues/193) gave a finite-mode argument. Part 2 below develops [Han's paired trial state](https://github.com/youn34756-ship-it/PC-289-F12/blob/5c3aa3f13faee4d9bcdb4e8a7ea6572b039c31c9/PC-000597/PROOF.md) quantitatively. A mixed-parameter instability is classical. The main claim here is the matching exponent on the two sides in the small-charge regime. In particular we prove the indirect-energy bound
$$
 \mathcal I := \left\langle\sum_{i<j}|x_i-x_j|^{-1}\right\rangle
          -\tfrac12 D(\rho,\rho)\ \ge\ -C q^{1/4} T, \qquad
 D(f,g)=\iint\frac{f(x)g(y)}{|x-y|}\,dx\,dy, \tag{1}
$$
where $\rho$ is the spin-summed electron density, $\int\rho=N$. The bound obtained directly from a density-only exchange-correlation inequality and the kinetic energy inequality has $q^{1/3}$ in place of $q^{1/4}$.

Sections 1–2 below and [Sections 3–4](fluctuations.md) prove (1). [Section 5](nuclei.md) treats the point nuclei and the endpoint. [Sections 6–7](trials.md) give finite counterexamples.

## 1. Kinetic estimates

We use the ordinary heat kernel diamagnetic inequality
$|K_r^A(x,y)|\le k_r(x-y)=(4\pi r^2)^{-3/2}\exp(-|x-y|^2/(4r^2))$
for $K_r^A=\exp(-r^2(-i\nabla+A)^2)$. See the discussion of (2.4) in [Frank, Lieb and Seiringer](https://arxiv.org/abs/math-ph/0610062). The square root in the problem is the spin-independent operator. Constants denoted by $C$ may change.

Use the joint law with density $|\Psi|^2$ including discrete spin. Write $\mathcal E_i(f)$ for the integral over the other variables and spins of
$$
 \iint_{\mathbb R^3\times\mathbb R^3}\frac{|f(\ldots,x,\ldots)-f(\ldots,y,\ldots)|^2}{|x-y|^4}\,dx\,dy .
$$
By the scalar identity $\sqrt u=c_*\int_0^\infty(1-e^{-r^2u})\,dr/r^2$,
$$
 \sum_i\mathcal E_i(|\Psi|)\le C T,\qquad
 [\sqrt\rho]^2_{\dot H^{1/2}}\le C T,\qquad
 \int\rho^{4/3}\le C q^{1/3} T. \tag{2}
$$
For the first, integrate the two-point nonnegative defect
$$
 \tfrac12 k_r(x-y)(|\Psi(x)|^2+|\Psi(y)|^2)
 -\operatorname{Re}(\overline{\Psi(x)}K_r^A(x,y)\Psi(y)).
 \tag{3}
$$
It dominates half the free kernel times the squared modulus difference. Integration in $r$ gives the kernel $C|x-y|^{-4}$. The second estimate follows by the reverse triangle inequality on the vector of all slices defining $\sqrt\rho$, applied to $|\Psi|$. Throughout, the seminorm squared uses the double integral above.

For the last estimate let $P_E$ project onto one-particle kinetic energies $\sqrt{(-i\nabla+A)^2}\le E$. Its local trace per unit volume including spin is at most $C q E^3$ by $P_E\le e K_{1/E}^A$ and heat kernel domination. The localized trace estimate follows also by squaring the Hilbert–Schmidt norm of a half-time kernel. The one-particle density matrix, with trace $N$, satisfies $0\le\gamma\le1$ by antisymmetry (each normalized spin orbital can occur at most once). Thus $P_E\gamma P_E$ has density at most $C q E^3$. The complementary piece $(1-P_E)\gamma(1-P_E)$ has density at least $(\sqrt\rho-\sqrt{C q E^3})_+^2$ by the triangle inequality on an orbital expansion. Integrate over space and $E>0$ to get the bound from $T$. In particular the direct Coulomb integral is finite by interpolation and the Hardy–Littlewood–Sobolev inequality, or by splitting the kernel at one and using Young's inequality with the local kernel in $L^2$ and $\rho$ in $L^{4/3}$. Infinite electron repulsion requires no lower bound argument.

**Crowding estimate.** Let $k=Kq$ with $K$ a sufficiently large fixed integer. Use the same $K$ for all states and all radii. Let $d_i$ be the distance from $x_i$ to its $k$-th other electron, infinite if absent. Then
$$
 \mathbb E\sum_i d_i^{-1}\le C T . \tag{4}
$$
At fixed $r$ restrict (3) to pairs inside the same cube of a partition of side $3r$. In each cube $Q$, $\int_Q k_r(x-y)\,dy\ge a>0$ for $x\in Q$. Condition on which labelled particles are in $Q$, fixing also the exterior coordinates and spins, but retaining all spins inside. For $n$ inside, the conditional normalized state is antisymmetric in these $n$ variables. The restricted defect summed over them is nonnegative, and at least
$$
 a n - \operatorname{Tr}(1_Q K_r^A 1_Q)\ge a n-C_0 q
$$
by Pauli exclusion on $L^2(Q;\mathbb C^q)$ and the same localized trace bound. This restriction uses the original complex state and the full-space kernel, without any boundary operator. If $n\ge Kq$ it pays at least $an/2$. For each of the $3^3$ shifts by multiples of $r$ in the three coordinates sum the estimate over its cubes. Every electron whose $k$-th neighbour is at distance below $r$ lies in at least one such overfilled cube, by choosing the shifts placing it in the middle third in every coordinate. Each partition was bounded by the whole nonnegative defect. Integrating $dr/r^2$ proves (4).

## 2. Localizing a singular counting weight

For a cube $Q$ of side $\ell$ and nonnegative $V$ let $B=\sup_{u>0}u|\{x\in Q:V(x)>u\}|^{1/3}$. We will use
$$
 \int_Q V|f|^2\le C B\left(
 [f]^2_{\dot H^{1/2}(Q)}+\ell^{-1}\int_Q |f|^2\right). \tag{5}
$$
Here the double integral is restricted to $Q^2$. To verify (5), put $A_j=\{|f|>2^j\}$ in $Q$, $a_j=|A_j|$. By integrating the distribution function, $\int_{A_j}V\le C B a_j^{2/3}$. It suffices to bound $S=\sum_j 4^j a_j^{2/3}$. For $f_j=\min((|f|-2^j)_+,2^j)$ the sum of the seminorms squared is bounded by that of $f$, by the disjoint truncation intervals. If $0<a_j\le |Q|/2$, each $x\in A_{j+1}$ has at least $a_j$ volume of $Q\setminus A_j$ within distance $C a_j^{1/3}$ (intersect with an axis-parallel cube of this scale). Thus the $j$-th energy pays $c4^j a_{j+1}a_j^{-1/3}$. For larger $a_j$ the latter expression is covered by $C4^j a_j/\ell$. Zero terms are omitted. Hölder gives
$$
 S/4=\sum_j4^j a_{j+1}^{2/3}
 \le\left(\sum_j4^j a_{j+1}a_j^{-1/3}\right)^{2/3} S^{1/3}.
$$
First truncate $|f|$ above, so $S$ is finite, then use monotone convergence. This proves (5), including its uniformity in the size of the cube.

Fix all particles except $i$, let $\mu$ be the counting measure of the others and $d(x)$ their $k$-th distance from $x$. Define for $\lambda\ge1$
$$
 V_\lambda(x)=\int_0^\infty\min(1,\mu(B(x,r))/\lambda)\,\frac{dr}{r^2},
$$
where balls in this part are Euclidean. We claim
$$
 \mathbb E\sum_i V_\lambda^{(i)}(x_i)
 \le C\big[1+(q/\lambda)^{1/3}\big] T . \tag{6}
$$
The superscript indicates whose coordinate is omitted. For a measure of total mass at most $k$, $V_\lambda\le C(M\mu/\lambda)^{1/3}$ by splitting where $r^3M\mu=\lambda$, with $M\mu=\sup_{r>0}\mu(B(x,r))/r^3$. The weak $(1,1)$ ball maximal inequality for measures gives $B\le C(k/\lambda)^{1/3}$ in (5). This follows by the disjoint ball covering argument with fivefold enlargement. If $d=\infty$ use (5) on increasing cubes, with no mass term in the limit.

Otherwise $d$ is 1-Lipschitz. For each dyadic $s$ cover $\{s\le d<2s\}$ by the cubes of a grid of side $s/100$ that meet it. On each selected cube $Q$ we have $s/2<d<3s$. The union of the balls of radius $s/4$ centred there contains fewer than $k$ points of $\mu$ because it lies in a ball of radius $s/2$ at a point with $d\ge s$. Bound the part of $V_\lambda$ below $s/4$ by the corresponding weight of just these points. The rest costs at most $4/s$. Apply (5) to the slice $|\Psi|$ and sum. The selected cubes have bounded overlap including across scales, so the double integrals also have bounded overlap. The mass terms are controlled by $C[1+(k/\lambda)^{1/3}]\int|\Psi|^2/d$. Integrate the other coordinates and sum in $i$. Equations (2) and (4) give (6). The set of coincidences has measure zero.
