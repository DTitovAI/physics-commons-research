# Crystallization from the pressure derivative of the planar Gaussian

**Partial result.** We propose a partial result for Morse interactions. In the plane, for $\alpha>\log 8$ the resulting order is triangular. In three dimensions for sufficiently large fixed $\alpha$ it is relaxed HCP. The planar inverse-power family and the pressure-normalized Gaussian comparison have prior work by Sun and Sun–Hu and are included for context and verification.

**Written theorem for PC-6135.** All pair sums count an unordered pair once. Part I uses a deterministic interval proof, [Part II](certificate.md). A separate [three-dimensional argument](space.md) concerns steep Morse interactions. The geometry asserted here is local. A single global orientation or a prescribed macroscopic shape is not required.

## 1. Statement

Let $\Lambda=\mathbb Z(1,0)+\mathbb Z(1/2,\sqrt3/2)$, $b=\sqrt3/2$. Use free, distinct particle positions in the plane and the actual Euclidean pair distances. The following families are included, with arbitrary positive changes of energy and length unit.

* $V(r)=A r^{-p}-B r^{-q}$ for **every real $p>q>2$**, $A,B>0$.
* $V(r)=e^{-2\alpha(r-1)}-2e^{-\alpha(r-1)}$ for **every $\alpha>\log 8$**.

For these families let $a>0$ be a stationary spacing for the triangular energy
$$
e(a)=\tfrac12\sum_{z\in\Lambda\setminus\{0\}}V(a|z|).
$$
Such a spacing exists and is unique. For every finite configuration $X$,
$$
E_V(X)\ge |X| e(a).
$$
There are finite minimizers for every particle count, with minimum $Ne(a)+o(N)$. For **every** sequence with $N\to\infty$ and energy $Ne(a)+o(N)$ there are particle centers and a subsequence along which the translated counting measures converge locally weakly to the counting measure on $aO\Lambda$, with $O$ an orthogonal transformation. The coordinates of the sequence are never dilated as a function of $N$. In fact for any fixed local weak neighborhood of this orbit of lattices the fraction of centers outside it tends to zero.

For inverse powers, $a=(p A Z_p/(q B Z_q))^{1/(p-q)}$, $Z_j=\sum_{z\ne0}|z|^{-j}$ on $\Lambda$. Thus the result includes the particular planar 12–6 question, with $a=(Z_{12}/Z_6)^{1/6}$ and $e(a)=-Z_6^2/(2Z_{12})$ when $A=1,B=2$. This is a mathematical proof with an integer interval calculation. There is no Lean verification of this paper.

## 2. A sufficient condition with signed Gaussian weights

Use coordinates $x=\text{physical position}/(a\sqrt b)$ and profile variable $s=b|x|^2$, so $s=(r/a)^2$. The reference lattice $\mathcal L=b^{-1/2}\Lambda$ has covolume one and is isometric to its reciprocal for the Fourier convention $e^{-2\pi i x\cdot\xi}$. Write $\sum'$ for the sum over its nonzero vectors with $n=b|x|^2$, including all multiplicities. Put
$$
P(t)=t\sum' n e^{-tn}>0,\qquad L=\pi/b.
$$
The argument works whenever
$$
V(a\sqrt s)=\int_0^\infty e^{-ts}\,d\nu(t),\qquad \int P\,d\nu=0,                 \tag{1}
$$
where $\nu$ is nonpositive below one cut and nonnegative above it. Require positive mass arbitrarily far to the right, absolute convergence at each $s>0$, and $\int(P(t)+\sum'e^{-tn})\,d|\nu|(t)<\infty$. Gaussian measures with a continuous density suffice below. For general measures a mass exactly at the cut has no effect on the comparison. Assume for the finite existence conclusion the binding and short-distance hypotheses verified in §6.

For any fixed configuration $X$ in these coordinates set
$$
G_X(t)=\frac{\sum_{i\ne j}e^{-t s_{ij}}-N\sum'e^{-tn}}{P(t)} .
$$
The central claim is **$G_X'(t)\ge0$ for every $t>0$**. With $m(t)=\sum'n^2e^{-tn}/\sum'ne^{-tn}$, this amounts to the unrestricted comparison with $\mathcal L$ for
$$
D_t(s)=(m(t)-1/t-s)e^{-ts}.                                                  \tag{2}
$$
Indeed $P'/P=1/t-m$. The subtraction $1/t$ is essential. These test functions have zero pressure, $\sum'nD_t'(n)=0$.

Once this claim holds, subtract $G_X(t_0)$ at the cut $t_0$ under the integral $\int G_X(t) P(t)\,d\nu(t)$. Each side contributes nonnegatively. More precisely
$$
2(E_V-Ne(a))=\int_0^\infty G'_X(u) K(u)\,du,                                  \tag{3}
$$
where $K(u)=-\int_{(0,u]} P\,d\nu$ below the cut and $K(u)=\int_{[u,\infty)}P\,d\nu$ above it, up to endpoint choices on a null set. This follows by Tonelli on each nonnegative term. In particular $K$ is strictly positive on a whole interval with $u>10$ arbitrarily far above the cut.

## 3. Two types of pressure derivatives

Let $T$ denote planar Fourier transform on radial profiles. Then $T^2=1$ and
$$
T(e^{-zs})=(L/z)e^{-L^2s/z}\quad(\Re z>0).
$$
If $W$ has a real radial Schwartz minorant $H$ with $TH\ge0$, $TH(0)=0$, and $H=W$ at the nonzero reference shells with $TH$ zero there, Poisson summation gives $H(0)=-\sum'W(n)$. For $\mu=\sum_j\delta_{x_j}$ we have the identity
$$
\sum_{i\ne j}W(s_{ij})-N\sum'W(n)=
\sum_{i\ne j}(W-H)(s_{ij})+\int_{\mathbb R^2} TH(b|\xi|^2)|\widehat\mu(\xi)|^2\,d\xi. \tag{4}
$$
Here and below $TH(b|\xi|^2)$ means evaluation of the transformed profile.

The [certificate lemma](certificate.md) proves the following for $u\ge L$. It produces a radial Schwartz function $\Phi$, with $\Phi=W$ to first order on every positive shell in the residue set $\mathcal N$ below and $T\Phi$ zero there to first order. Both $W-\Phi$ and $T\Phi$ are positive for $s>0$ off $\mathcal N$. This holds for either of these inputs:
$$
\begin{aligned}
 W_A(s)&=\frac{m(u)-1/u-s}{1+1/u-m(u)}e^{-u(s-1)},\\
 W_B(s)&=\frac{s+c}{u(1+c)-1}e^{-u(s-1)},\qquad
 c=\frac{\sum'(u n^2-2 n)e^{-un}}{1+\sum'(1-u n)e^{-un}}.
\end{aligned}                                                               \tag{5}
$$
The denominators are positive as verified there. $\mathcal N$ consists of positive integers congruent modulo 36 to
$$0,1,3,4,7,9,12,13,16,19,21,25,27,28,31.$$
This superset of all positive reference norms contains neither 2 nor any number strictly between 1 and 3. The residue inclusion follows by reducing $j^2+jk+k^2$ modulo 36.

In fact $\Phi(0)+\sum'W(n)=T\Phi(0)$ and $\sum'n W'(n)=-T\Phi(0)$ by applying Poisson summation to $\Phi(\lambda s)$ and differentiating at $\lambda=1$. For A, $T\Phi(0)=0$ and $(W_A-\Phi)(0)>0$ by the certificate. For B the formula for $c$ makes $\sum (W_B(n)+nW_B'(n))=0$, now **including zero**. Thus $W_B(0)=\Phi(0)$ and $T\Phi(0)=\sum W_B(n)>0$.

For $t\ge L$ use A with $u=t$ and $H=\Phi$. It differs from (2) only by a positive normalization of the input. For $0<t<L$, $T D_t$ is a positive multiple of $(s+c)e^{-u s}$ with $u=L^2/t$. Indeed differentiating the Gaussian transform gives the slope $u/t$ inside the polynomial before multiplication by $L/t$. The constant-to-slope ratio must equal $c$, since differentiating the lattice Poisson identity for $D_t$ gives $\sum(TD_t(n)+n(TD_t)'(n))=0$ and (5) has a unique solution for that ratio. For $W=T W_B$ set $H=T(W_B-\Phi)$. Its two slacks are $T\Phi$ and $W_B-\Phi$ in that order and $TH(0)=0$. Thus (4) applies to both orientations, proving the central claim. It is the energy derivative that is used on either side of $L$. No matching of the two auxiliary functions at $L$ is needed.

## 4. Why the comparison forces an entire local crystal

Take any asymptotically minimizing sequence. The exact limits of the infima are justified in §6. If a positive fraction of centers fail a fixed neighborhood test along a subsequence, restrict to that subsequence. By (3), $G'_X(u)/N$ converges to zero in the weighted $L^1$ sense. Pass to a further subsequence with summable weighted integrals and select **one fixed** $u>10$ with $K(u)>0$ and $G'_X(u)=o(N)$. This is possible even on an interval arbitrarily far out. Use its type A comparison. The two nonnegative terms of (4) are $o(N)$ separately. Write $R=W_A-\Phi$. The field
$$
h_X(x)=\sum_j\Phi(b|x-x_j|^2)
$$
has squared $L^2$ norm $o(N)$ by Plancherel and boundedness of $T\Phi$.

The following selection also works inside any designated fraction $\epsilon N$ of the centers, where $\epsilon>0$ is fixed.

1. Discard possible centers with another particle at $s\le1/2$. There are $o(N)$ of these by strict positivity and continuity of $R$ there, including at zero. The remaining possible centers are uniformly separated. **All particles** remain in the field and in the configuration.
2. At any fixed radius $M\ge1$, the balls around these centers overlap at most $C M^2$ times. The sum over centers of the local integrals of $|h_X|^2$ is $o(N)$, as is the sum of all ordered off-diagonal $R$ costs internal to those balls. The sum of their particle counts is at most $CM^2N$.
3. Impose the count bound $C_\epsilon M^4$ at all dyadic $M\ge1$. By summing the Markov bounds, choosing $C_\epsilon$ sufficiently large excludes at most $\epsilon N/4$ centers. By the two $o(N)$ estimates, one may choose among the survivors centers with both errors tending to zero for every fixed ball. For instance enforce errors below $1/k$ in the ball of radius $k$ once the exceptional count is below $\epsilon N/4$, increasing $k$ by diagonal selection.

Translate these centers to zero. The count bounds give subsequential vague compactness by extracting finite lists on expanding balls, or by local boundedness of positive measures. On each fixed smaller ball the particles are eventually separated by the first test applied to the local pair error. The limit is therefore a simple locally finite set $Y$ containing the origin. Every distinct pair has $s\in\mathcal N$. The polynomial count bound and rapid decay give uniform convergence of the fields on compact sets to $h_Y$, first with a continuous cutoff and then by removing it. The local integral bound gives $h_Y\equiv0$.

At a site of $Y$ the sum of $W_A$ over all other sites equals $-\Phi(0)=\sum'W_A(n)$. Measure distances temporarily in units $1/\sqrt b$, so the minimum distance is at least 1. At distance 1 the value is $-1$. All later squared distances are integers $n\ge3$, and by (5) and the bound $0\le -W_A'(1)<1/10$,
$$
0<-W_A(n)\le [1+(u+1)(n-1)]e^{-u(n-1)} .
$$
At squared distance $n$ there are at most $(2\sqrt n+1)^2\le 9n$ sites by disjoint disks. The entire later negative contribution has magnitude below $1/10$: bound each factor at $u=10$ by monotonicity and sum the geometric series with quadratic weight starting at $n=3$. The reference sum is at most $-6$. Consequently **each** site in $Y$ has at least six unit neighbors. Angular separation at least $\pi/3$ forces exactly six at equal angles. A shared edge fixes the six outgoing directions at the next site, hence iteration fills a triangular lattice. There is no extra site since the covering radius is $1/\sqrt3$.

The selected center therefore converges to the required lattice, contradicting any fixed open-neighborhood failure for a positive fraction. Taking all centers in the selection proves the subsequence statement directly. Undoing the fixed choice of units gives $aO\Lambda$ and its full translation group, since any period must carry the origin to a site and every lattice vector is a period. This argument requires no a priori uniform separation along the original sequence.

## 5. The two potential families

For clarity, the exponent range exhausts the stable planar Mie class with $p>q>0$ and positive coefficients. If $q\le2$, choose a square grid with fixed spacing so large that $V(r)\le-(B/2)r^{-q}$ at every nonzero grid distance. Take growing squares. For indices in the middle half of each side, summing over index rings of max norm $k$ out to a quarter of the side gives a negative multiple of $\sum k^{1-q}$ per such site, and all other terms are negative. Thus the energy per particle is unbounded below.

For inverse powers with $p>q>2$ use $r^{-p}=\Gamma(p/2)^{-1}\int_0^\infty t^{p/2-1}e^{-t r^2}\,dt$. Scaling $r=a\sqrt s$ gives two densities whose positive-to-negative magnitude ratio is strictly increasing from zero to infinity. Absolute summability follows by $p,q>2$, including after one dilation derivative. The spacing in §1 satisfies (1).

For Morse use
$$
e^{-k\sqrt s}=\frac{k}{2\sqrt\pi}\int_0^\infty t^{-3/2}e^{-k^2/(4t)}e^{-ts}\,dt,\quad k>0.
$$
This identity follows by a Gaussian integral (substitute $x=k/(2\sqrt t)$, then use $x-c/x$ together with the reflected substitution $x\mapsto c/x$). With $k=\alpha a$ the ratio of the positive and negative densities is
$\exp(\alpha-3k^2/(4t))$. Again it crosses 1 once, with strict positivity on the entire far tail. Absolute convergence in (1) follows by summing the two exponentials and their dilation derivatives on the lattice. In both cases $\int P\,d\nu=-a e'(a)$.

For $\alpha>\log 8$, $\int_{\mathbb R^2}V(|x|)dx=2\pi\alpha^{-2}(e^{2\alpha}/4-2e^\alpha)>0$. The lattice Riemann sum shows $a^2 e(a)$ tends to this integral divided by $2b$ as $a\downarrow0$. Exponential decay controls the Riemann sum tails uniformly by annular counting. For large $a$ the energy is negative and tends to zero. There is an interior stationary spacing. If there were two, (3) and trial patches would show that both achieve the same bulk energy. Patches from the second lattice would then satisfy §4 for the first. Away from the boundary they have the second spacing, so these must agree. This proves uniqueness without monotonicity assumptions about the pressure curve. At $\alpha<\log8$ the negative integral rules out stability by using increasingly dense then increasingly large lattice patches. The borderline $\alpha=\log8$ is outside the theorem.

## 6. Finite clusters and the limiting infimum

The comparison already gives stability. In a triangular patch of cardinality $N$ consisting of a square of lattice indices of side $\lfloor\sqrt N\rfloor$ and at most two partial extra rows or columns, the fraction of missing neighbors at any fixed offset tends to zero. Absolute summability and dominated convergence give energy per particle tending to $e(a)$. In particular no finite first moment assumption on the attraction is needed when $2<q\le3$.

Both potentials are strictly negative beyond a fixed distance. For Morse allow coincident particles provisionally by continuity. The bound extends by approximation. For Mie, the divergence at zero and a finite lower bound for the remaining pairs exclude collisions on minimizing sequences at fixed $N$. Induct on $N$. A minimizing sequence has a subsequence on which all distances converge in $[0,\infty]$. If there are several finite-distance components, put minimizers of their sizes at large finite separations. All cross energies become strictly negative, contradicting minimality of the limiting sum. Otherwise compactness up to translation gives a minimum. A Morse coincidence is impossible: move two coincident points by opposite vectors of length $\epsilon$. Interactions with the other points at that site decrease to first order, as does their mutual interaction, because $V'(0+)<0$. Interactions with all distinct sites change in total by $O(\epsilon^2)$. This completes the existence and limit arguments.

## 7. Scope and prior work

[Xulei Sun, v1](https://doi.org/10.5281/zenodo.25592138) and [Xulei Sun and Ruiyang Hu, v2](https://doi.org/10.5281/zenodo.25620121) already treat all planar Mie exponent pairs $p>q>2$, including local order. See Theorems 1.2–1.4, the [description of the Gaussian construction](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/STATUS.md#L45-L64) and [the representation code](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/LJ/Gen/Rep.lean#L286-L318). The pressure-normalized Gaussian comparison is already present there. We claim no priority for those results or that method.

The v1 and v2 records were created on 24 and 25 December 2026 UTC, respectively. The v2 PDF itself is dated 24 December. We inspected the source and did not replay the full Lean development. The demonstration with the two polynomial Gaussian inputs below is our implementation of the comparison. The claims for review here concern the Morse applications, particularly the separate spatial proof.

The [catalogue question](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/) asks for explicit sufficient families and particle-centered local convergence. See [Blanc and Lewin, §2.1](https://arxiv.org/abs/1504.01153). [Bétermin on Morse](https://arxiv.org/abs/1901.08957) treats lattice optimization, and [Bétermin on Lennard–Jones](https://arxiv.org/abs/2104.09795) studies Bravais lattices. The inputs here are arbitrary free configurations. The asymptotic conclusion allows polycrystals.

The [OpenAI atomic interpolation preprint](https://github.com/openai/math/tree/main/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026) and [Colbrook, §§2–3](https://www.damtp.cam.ac.uk/user/mjc249/pdfs/lennard_jones.pdf) inform the Fourier construction. Colbrook treats bulk 12–6 energy. [FormalChem](https://aixiv.online/abs/2612.09675) also reports local 12–6 crystallization. [PC submission 6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981) and its [pinned proof](https://github.com/bochencs/pc6135-planar-mie-and-perturbed-lj-crystallization/blob/e04958bd19fb1d62fa023da91639ced82e5119e1/PROOF.md) claim a rectangle $[10,16]\times[5.5,7]$, individual exponent pairs and a perturbation result. We make no priority claim for these cases. The comparison here is with their stated scopes, without independently validating those proofs.

An input to the planar argument is the sign of the pressure-normalized **derivative** for every Gaussian scale. The certificate proves it directly with the two polynomial inputs and an additional period of interpolation. This eliminates parameter-by-parameter verification for signed densities with a single crossing. The proof uses one fast derivative and an $L^2$ field to force local order, including in the absence of a first-moment tail estimate. No numerical claim from the preceding certificates is used as an axiom. Earlier contributions [9436](https://github.com/OpenRSI-Foundation/physics-commons/issues/9436), [11841](https://github.com/OpenRSI-Foundation/physics-commons/issues/11841) and [12132](https://github.com/OpenRSI-Foundation/physics-commons/issues/12132) address different mechanisms or more restricted interactions.

