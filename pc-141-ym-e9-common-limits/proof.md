# When can lattice representatives have common inner limits?

Denis Titov · Independent researcher · [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E9/) · Partial result

## 1. Question and scope

Suppose we have candidate centered local columns at every cutoff. Their time curves can approach the right large-volume curves on every mesh subsequence while failing to have an actual mesh limit at any fixed volume. When can one correct the columns by an error tending to zero in the **ordered** norm limit?

We give an exact answer for corrections in a prescribed reducing subspace. There are two obstructions beyond matching the outer curves. The spectral measures of the columns must agree asymptotically in variation across mesh limits, and the part that cannot fit into **persistent local spectral multiplicities** must tend to zero. The latter test cannot be dropped even if all limiting measures have the same support and almost identical weights. Theorem 1 gives the optimal fixed-volume cost for every common inner target, including diffuse ones. Theorem 2 gives the ordered test without choosing any inner targets. Theorem 3 recovers its lattice inputs by taking limits of finite lists of exact periodic traces at each Wilson cutoff, using at most two marked slabs per reading. Theorem 4 shows when the same optimal cost can be attained using only the original columns and arbitrarily short forward time translates. Periods can be extremely long. Section 8 checks the more economical short-period route on a class of microscopic plaquettes.

These are results on the representative step in a selected phase. We do not establish the tests for a nonzero matched family on the physical YM-D15 trajectory. In particular no continuum construction, physical vacuum uniqueness or uniform mass gap is inferred.

### Setting

First fix spatial torus index $k$, suppressed in §§2–3. Take the full mesh sequence $N$, spacing $a_N\to0$, a positive semidefinite contraction $T_N$ with unit top vector $\Omega_N$, and a closed reducing space $\mathcal L_N\subset\Omega_N^\perp$. The prescribed columns $V_N:\mathbb C^d\to\mathcal L_N$ have bounded Hilbert–Schmidt norm on a tail. Use
$$
 X_N=T_N^{1/a_N}|_{\mathcal L_N},\qquad
 M_N(I)=V_N^*{\bf1}_I(X_N)V_N,\qquad
 \mathcal C=\{\text{weak subsequential limits of }M_N\}.
$$
Here $I\subset[0,1]$ is Borel, $x=e^{-E}$ and $x=0$ includes the kernel. Weak convergence means entrywise against continuous functions. Positive matrix measures of bounded trace mass are weakly sequentially compact on this interval by scalar compactness and polarization. Write $m(\mu)=\operatorname{tr}\mu([0,1])$.

For a positive finite matrix measure $\nu$ with $\nu(\{0\})=0$, require columns $J_N$ in $\mathcal L_N$ satisfying
$$
 \lim_{N,\ n a_N\to t} J_N^* T_N^n J_N=\int x^t\,d\nu(x)
 \quad(t\ge0).                                                     \tag{1}
$$
All nonnegative integer roundings are included. At zero the integrand and $T_N^0$ are identities. Define
$$
 r(x)=\inf_{U\ni x}\liminf_N\dim{\bf1}_U(X_N)\mathcal L_N,\qquad
 S=\{r\ge1\},\qquad S^+=S\cap(0,1].
$$
Take relatively open intervals. A countable basis suffices, with endpoints 0 and 1 treated in the relative topology. We use the usual spectral theorem and positive and trace-class operator conventions throughout. Rank can be infinite. A measure is **feasible** if it gives zero mass outside $S^+$ and
$$
              \operatorname{rank}\nu(\{x\})\le r(x)\qquad(x>0).     \tag{2}
$$
An excited level tending to $x=1$ is allowed at this stage.

For finite positive matrix measures $\mu,\nu$ put
$$
 D^2(\mu,\nu)=\int b(A,B)\,d\tau,\qquad
 b(A,B)=\operatorname{tr}(A+B)-2F(A,B),\qquad
 F(A,B)=\|\sqrt A\sqrt B\|_1,                                      \tag{3}
$$
where $A,B$ are densities against $\tau=\operatorname{tr}(\mu+\nu)$ and $\|\cdot\|_1$ is trace norm. Use zero for a null integral. Any common dominating measure gives the same answer by homogeneity. This is the ordinary squared Bures distance integrated over the energy variable. We include the distance arguments below.

## 2. Exact cost

**Theorem 1.** Equation (1) is possible if and only if $\nu$ is feasible. In that case
$$
 \min_{J\ {\rm satisfying}\ (1)}
      \limsup_N\|J_N-V_N\|_{\rm HS}^2
       =\sup_{\mu\in\mathcal C} D^2(\mu,\nu).              \tag{4}
$$
The left side is achieved by one sequence. The sets in (2) and (5) are measurable since $\{r<j\}$ is relatively open for every finite integer $j$. There is no uniform complexity or spatial locality restriction on the corrections inside $\mathcal L_N$.

**Time zero.** For the measures of $J_N$, weak convergence to $\nu$ implies (1). For $t>0$ this follows from uniform convergence of $x^{n a_N}$. At zero, first remove $[0,\delta]$ using weak convergence, positivity and $\nu(\{0\})=0$, then use uniform convergence away from zero. Conversely, convergence at nonnegative integer physical times fixes the weak limit by polynomial approximation, with the zeroth moment read at $n=0$. Even if no target is specified, common limits for all roundings force no mass at zero. If a limiting trace mass $c>0$ were there, choose successively finer meshes carrying at least $c/2$ on $[0,\exp(-j^2))$. This uses the weak lower bound on relatively open sets. At $n=\lceil 1/(j a_N)\rceil$ the trace loss compared with $n=0$ is at least $(1-e^{-j})c/2$ along that subsequence, although $n a_N\to0$.

**Rank necessity.** For each $x$ and neighborhood $U$ choose a continuous cutoff between zero and one, supported in $U$ and equal to one at $x$. The rank of its matrix integral for $J_N$ is at most the dimension counted in $U$. Rank at the limit is at most the liminf, and the limiting integral dominates the atom at $x$. If $r(x)=0$, a neighborhood has zero limiting measure by using a cutoff equal to one on a smaller neighborhood. A countable subcover proves the support assertion. Also $S$ is closed, since a neighborhood witnessing rank zero works for its interior points.

**Two finite-dimensional facts.** Given a map $U$ with $U^*U=A$ into a space of dimension at least $\operatorname{rank}B$, the minimum of $\|U-W\|_{\rm HS}^2$ over $W^*W=B$ is $b(A,B)$. Write $W=Z\sqrt B$ with $Z$ isometric on the support of $B$. Maximizing the real cross trace aligns $Z$ with the polar factor of $U\sqrt B$ on its initial space, extending it isometrically on the remaining support. The maximum is $\operatorname{tr}\sqrt{\sqrt B A\sqrt B}=F(A,B)$. This also proves that $F$ increases in either argument in positive order, by eigenvalue monotonicity and symmetry.

For a partition into finitely many Borel bins $I$, the sum of $b(\mu(I),\nu(I))$ is at most (3). Indeed on each bin use factors into $L^2(I,\tau;\mathbb C^d)$ obtained pointwise by this same optimal alignment. Measurability follows, for example, by taking the first unitary from a countable dense list within $\epsilon$ of the optimum in the square matrix problem and letting $\epsilon\downarrow0$. Conversely as the mesh of interval partitions tends to zero these sums tend to (3). Bin averages of the two densities converge in $L^1(\tau)$ by continuous approximation and contractivity of averaging. Their traces are bounded by one, so continuity on a compact matrix set gives convergence of the integrals. Boundaries inside $(0,1)$ may avoid any specified countable set.

**Lower bound in (4).** Extract a subsequence for $\mu\in\mathcal C$. Apply the factor inequality in each spectral bin to the projected columns, taking boundaries null for both limits. Sum, pass to the limit inferior along this subsequence, and refine. Then take the supremum over $\mu$.

**Construction.** Fix an interval partition with interior boundaries null for $\nu$ only. Allocate each endpoint to just one bin. For each bin $I$ its relative interior has eventually at least $\operatorname{rank}\nu(I)$ spectral dimensions. In fact, $d$ distinct points of $S^+$ there give $d$ disjoint neighborhoods with at least one dimension each on a common tail. If there are fewer, the measure there is atomic and disjoint neighborhoods supply at least the sum of the atom ranks, by (2) and the integer liminf. This covers relative endpoints as well. The same argument shows that $x\in S^+$ with $r(x)<d$ is isolated in $S^+$.

In the spectral space for each bin replace the projected columns by optimal factors with Gram matrix exactly $\nu(I)$. Sum over bins to obtain $J_N$. Its squared cost at this partition is
$$
              \sum_I b(M_N(I),\nu(I)).
$$
To bound the limsup, extract a subsequence realizing it and further extract weak limit $\mu$ and matrix limits $A_I$ of the bin masses. We need not avoid atoms of $\mu$ on the boundaries. For each bin, $A_I\succeq\mu(I^\circ)$ by the open-set bound applied to scalar quadratic forms, and $\sum_I\operatorname{tr} A_I=m(\mu)$. Thus the sum of limiting fidelities is at least $\sum_I F(\mu(I^\circ),\nu(I))$. This in turn dominates the integral of the pointwise fidelities by the bin inequality, using a separate boundary bin of zero $\nu$-mass. The limiting cost is at most $D^2(\mu,\nu)$.

Choose partitions of diameter tending to zero. At stage $j$ choose an increasing mesh-index threshold beyond which all bin dimensions suffice and the cost is at most the right hand side of (4) plus $1/j$. Use each stage until the next threshold. For continuous tests the new matrix integrals differ from those of $\nu$ by at most twice the modulus of continuity at the bin diameter times $m(\nu)$ in trace norm. This gives one full sequence and proves the theorem.

**Optional restriction to the prescribed columns.** The same theorem applies with $\mathcal L_N$ equal to the closed span of the $T_N^j V_N e_i$ for $j\ge0$. It is reducing by self-adjointness. In this version one may approximate the constructed columns within $1/N$ by finite combinations of those translates, without changing (1) or (4). One must compute the ranks in this smaller space. There is no bound on the largest translate in this argument.

## 3. Ordered criterion

Restore $k$. Let $\nu_\infty$ be the matrix spectral measure of a fixed finite list in the proposed continuum phase in the coordinate $x=\exp(-H)$, so it has no mass at zero. Write $\|\sigma\|_{\rm var}$ for total variation with trace norm, equivalently the integral of the trace norm of the density. Define
$$
 \Delta_k=\sup_{\mu,\sigma\in\mathcal C_k}\|\mu-\sigma\|_{\rm var},
 \qquad
 L_k(\mu)=\operatorname{tr}\mu([0,1]\setminus S_k^+)
       +\sum_{x\in S_k^+}\sum_{j>r_k(x)}\lambda_j^\downarrow(\mu(\{x\})),   \tag{5}
$$
where eigenvalues decrease and only countably many terms can contribute. Assume bounded mass at each fixed $k$ and $m(\mu)\le M$ on all cluster sets for large $k$. Choose any one $\mu_k\in\mathcal C_k$ at each volume.

**Theorem 2.** The following are equivalent.

* There are representatives satisfying (1) for some inner measures $\nu_k$ at every $k$, with the time pairings tending as $k\to\infty$ to those of $\nu_\infty$, and $\lim_k\limsup_N\|J_{Nk}-V_{Nk}\|_{\rm HS}=0$.
* The chosen $\mu_k$ converge weakly to $\nu_\infty$, $\Delta_k\to0$ and $L_k(\mu_k)\to0$.

In particular the choice of cluster does not affect the conjunction. For the fixed-volume correction cost $c_k$, defined as the infimum of the **squared** cost over all feasible inner measures, we have for any $\mu\in\mathcal C_k$ and $M>0$ as above
$$
 \max\{L_k(\mu),\Delta_k^2/(16 M)\}\le c_k\le L_k(\mu)+\Delta_k.          \tag{6}
$$

**Proof.** The finite factor formula and the trace ideal Cauchy–Schwarz inequality give
$$
 \|\mu-\nu\|_{\rm var}\le
   (\sqrt{m(\mu)}+\sqrt{m(\nu)})D(\mu,\nu),\qquad
 D^2(\mu,\nu)\le\|\mu-\nu\|_{\rm var}.
$$
For the first inequality expand the difference of the two optimal Gram factors' products and integrate. For the second, $b(A,B)\le\|\sqrt A-\sqrt B\|_{\rm HS}^2$. Put $C=\sqrt A-\sqrt B$. Pair $A-B=\sqrt A C+C\sqrt B$ with $\operatorname{sign}C$. In an eigenbasis of $C$ the resulting trace is $\sum_i |c_i|(\sqrt A+\sqrt B)_{ii}\ge\sum_i c_i^2$, giving the claim. The triangle inequality for $D$ follows pointwise by aligning two pairs to the same middle factor in dimension $d$, then by Minkowski with one common dominating measure.

Outside $S_k^+$ all the mass costs its trace. At an atom, fitting a rank at most $r$ factor costs at least the sum of the discarded eigenvalues. Indeed on the kernel of the proposed factor the squared error equals the trace of the original Gram matrix compressed there, bounded below by that sum by diagonalization. Both lower bounds on the discarded mass are attained simultaneously for a single $\mu$ by discarding the forbidden part and truncating each offending atom in its own eigenbasis. This gives a feasible $\nu_k$ with
$$
 D^2(\mu,\nu_k)=\|\mu-\nu_k\|_{\rm var}=L_k(\mu).
$$
For any common target $\nu$ of squared cost $c$ in (4), two cluster measures have $D$-distance at most $2\sqrt c$, hence trace variation distance at most $4\sqrt{Mc}$. Conversely the truncated target has cost against every cluster at most $\Delta_k+L_k(\mu)$ by variation. This proves (6). For necessity, if the representatives exist then the target masses are bounded on a tail by the time-zero conclusion, their measures converge weakly by integer times, and the first distance inequality gives the required weak limit for $\mu_k$. In the converse direction the truncated targets have the required weak limit. Apply Theorem 1 at each $k$ and use continuity of $x^t$ for fixed $t$, with the constant at zero. This proves the equivalence.

### One linear family

Take a countable linearly independent family of centered local labels after quotient by OS nulls, total on the complement in a given separable cyclic reconstruction. Such a family can be extracted from a dense linear set by separability and deleting linear dependencies. A fixed positive forward time shift of all labels is allowed if the shifted tests are admitted. It preserves totality because the heat operator on the complement is self-adjoint and injective. Use compatible prescribed columns on all prefixes and one common allowed reducing space per cutoff. Apply the test for each finite prefix. Choose the prefix length $d(k)$ tending to infinity slowly enough that (6)'s upper bound and the outer moment errors for powers $0,\ldots,d(k)$ on that prefix tend to zero, using successively larger volume thresholds. Use the truncated construction there and send later basis labels to zero at that $k$. Extend linearly. Each fixed vector is eventually covered, and every inner limit exists, even at early volumes. A finite basis just uses its full length. Conversely any such linear family implies the tests for all fixed prefixes. This argument does not exchange the two limits.

Nonzero norm of one centered target gives a nonzero complement. If the diagonal time curves there tend to zero at large time on this total family, the spectral projection at $H=0$ kills the complement, proving vacuum uniqueness given these inputs. Neither that decay nor the reconstructed phase is supplied by (6). Where [YM-E7](https://openrsi.foundation/openrsi-physics/data/yangmills.json) specifies local tests, those same tests and bounds must be available. Norm closeness in the ordered limit transfers any converging pairings of the prescribed columns by contraction, but does not prove a separate locality requirement on the corrected columns.

## 4. Failure tests and a diffuse example

All examples are finite-dimensional transfers at each mesh. Add one exact vacuum and assign each excited level transfer eigenvalue $x^{a_N}$ with $a_N=1/N$. Columns can be supplied by a slab mapping the vacuum to that column and adding its adjoint. On a compact interior energy range a fixed heat buffer can be undone in this mark with uniformly bounded cost.

1. **One missing direction.** At each $k\ge2$ take $k$ distinct $x_{i,k}$ in $[1/2,1/2+1/(4k)]$. Cycle a defect $i$ with $N$ through all $k$ positions. Give every level two directions except level $i$, which has only one. On label space $\mathbb C^2$ take atom $I_2/k$ at every full level and $\operatorname{diag}(1,0)/k$ at the defect, using the evident orthogonal factors. The allowed space is the whole complement. All cluster supports agree, the outer measure is $I_2\delta_{1/2}$ and $\Delta_k=2/k$. But $r_k=1$ at each of these points, zero elsewhere. Every cluster loses $(k-1)/k$. Retaining the first direction everywhere attains precisely this squared cost for every cluster. If instead one deletes a whole scalar level cyclically and spreads unit mass over the others, the diameter is $2/(k-1)$ and $S_k^+$ is empty.
2. **Moving mass with a fixed outer curve.** Alternate a scalar unit mass between $1/2$ and $1/2+1/(4k)$ with both levels always available. The loss vanishes and the weak outer limit is correct, but the diameter is two. The best common squared cost is $1/2$, attained with mass $1/4$ at each point. In square-root coordinates it is the squared radius of the pair of orthogonal unit vectors. Extra mass elsewhere only adds cost.
3. **Diffuse inner limit.** At each $k\ge2$ take $N$ equally spaced midpoints in $[1/4,3/4]$ and equal amplitudes $(1+(-1)^N/k)/\sqrt N$. The two cluster measures are $(1\pm1/k)^2$ times uniform probability $\gamma$ on this interval. All its points have infinite persistent rank. The diameter is $4/k$, and the exact optimal squared cost is $1/k^2$ by the distance between the two square-root densities and the common target $\gamma$. Any single finite atomic target at fixed $k$ costs at least $(1+1/k)^2$, even if its table grows with $k$, by mutual singularity. At a period of fixed physical length the thermal vacuum weight tends to zero since there are $N$ bounded-energy levels. This separates the criterion from fixed finite energy tables.
4. **Escape to infinite energy.** A scalar unit mass at $x_N=e^{-N}$ has zero positive-time limit but cannot keep unit norm with a common time-zero limit over all roundings. The loss is one. In contrast a level approaching $x=1$ from below need not be discarded at fixed volume.

## 5. From periodic traces to the two inputs

We now give the trace part of the result. At each mesh let $S_0$ be the raw positive semidefinite trace-class transfer with simple leading eigenvalue $\lambda>0$, $T=S_0/\lambda$, and suppose
$$
       \operatorname{Tr}T\le e^B,\quad B\ge0,\qquad
       \|T|_{\Omega^\perp}\|\le1-q,\quad 0<q\le1/2 .                 \tag{7}
$$
$B,q$ may depend arbitrarily on the cutoff. Section 6 supplies them on actual finite Wilson tori. For a finite list of raw marked slabs $B_i$ of common width $r_0$ write
$$
 A_i=B_i/\lambda^{r_0},\quad \|A_i\|\le K,\quad
 V_i=(1-P_0)T^\ell A_i\Omega,\quad P_0=|\Omega\rangle\langle\Omega|.
$$
Here $\ell\ge0$ is integer, for example $\lfloor h/a\rfloor$ for fixed physical buffer $h>0$. Empty padding on the input side equalizes widths. A mark bounded in absolute value by $K$ in a positive kernel integral gives this norm bound by domination by $K S_0^{r_0}$. Finite sums and counterterms can be charged by absolute values. All estimates below allow $K$ to grow.

**Theorem 3.** Use the full complement as $\mathcal L_N$. The following list of **exact** raw periodic traces at each mesh determines $\mathcal C_k$ and $r_k(x)$ for every $x>0$ by limits of specified readings. Write
$$
 m=\lceil 1/a\rceil,\quad u=(N+1)\lceil B+1\rceil,\quad
 \epsilon=\frac{1}{(N+1)(1+K)^2(1+2r_0+2\ell+um)},\quad
 D_0=\left\lceil\frac{B+\log(4/(q\epsilon))}{4\sqrt q}\right\rceil .
$$
Take unmarked traces of positive powers through length
$$
                   P=2D_0+2+2r_0+2\ell+um.                        \tag{8}
$$
For $1\le p\le 2D_0+1$ take
$$
 \operatorname{Tr}(S_0^p B_i),\qquad
 \operatorname{Tr}(S_0^p B_i^* S_0^{2\ell+jm} B_l),
                         \qquad 0\le j\le u .
$$
All lengths are at most $P$. A one-step trace denotes the diagonal integral, even if the geometry normally uses longer periods. With a different prescribed reducing subspace containing the columns, one additionally needs the blank power traces on that space for the rank test. No projected marked traces are required in that case. The assertion is about identifying limiting inputs. It does not turn a test of convergence into a decision from finitely many meshes.

**Finding the vacuum without knowing $\lambda$.** Over real polynomials $p$ of degree at most $D_0$, maximize
$$
 \frac{\operatorname{Tr}(S_0^2 p(S_0)^2)}
      {\operatorname{Tr}(S_0 p(S_0)^2)}
   =\widehat\lambda,\qquad
 \rho=\frac{S_0p(S_0)^2}{\operatorname{Tr}(S_0 p(S_0)^2)}
$$
where the notation uses a maximizing polynomial. This is an ordinary finite-dimensional generalized eigenvalue problem on the quotient by the denominator null space, which is also null for the numerator. Its entries are blank traces. For comparison only, insert the Chebyshev polynomial of the first kind
$$
 C_{D_0}\left(\frac{2s}{\lambda(1-q)}-1\right).
$$
Its magnitude off the vacuum is at most one. At the top it is at least $\frac12\exp(2D_0\sqrt q)$ since $\operatorname{arcosh}((1+q)/(1-q))=2\operatorname{artanh}\sqrt q$. The trial nonvacuum weight is at most $4e^B\exp(-4D_0\sqrt q)$. Hence the optimizer satisfies
$$
 1-\widehat\lambda/\lambda\le q\epsilon,\qquad
 \operatorname{Tr}((1-P_0)\rho)\le\epsilon.
$$
The second inequality uses (7). As $\rho$ commutes with $P_0$, its trace norm distance from $P_0$ is at most $2\epsilon$. Set $\lambda_+=\widehat\lambda/(1-q\epsilon)$, $\alpha=\lambda/\lambda_+\in[1-q\epsilon,1]$. Only $\lambda_+$ is needed for the readings.

**Cluster measures.** Use $\widetilde T=S_0/\lambda_+$ and $\widetilde A_i=B_i/\lambda_+^{r_0}$. Form
$$
 R_{il}(j)=\operatorname{Tr}(\rho\widetilde A_i^*
                 \widetilde T^{2\ell+jm}\widetilde A_l)
 -\overline{\operatorname{Tr}(\rho\widetilde A_i)}
           \operatorname{Tr}(\rho\widetilde A_l).
$$
Expansion of $\rho$ uses precisely the listed types. Substituting $P_0$ changes the two terms by at most $2\epsilon K^2$ and $4\epsilon K^2$. Removing all tildes then costs at most $(4r_0+2\ell+jm)\epsilon K^2$ by $1-\alpha^s\le s\epsilon$. This leaves $\langle V_i,T^{jm}V_l\rangle$, including $j=0$. The total error is $o(1)$ uniformly over the list of times. For each fixed positive integer $j$, $x^{jma}$ converges uniformly to $x^j$ on the closed interval. The mass bound in §1 now gives the moments of $M_N$ to vanishing error for every **fixed** $j$. Joint cluster points of these readings are exactly the moment sequences of $\mathcal C_k$, by compactness and density of polynomials. Taking unrelated subsequences for different entries would be invalid.

**Persistent dimensions.** Take relative open intervals $J$ with rational endpoints away from zero and allow $(c,1]$. Put
$$
 p_{u,J}(y)=\Pr\{\operatorname{Bin}(u,y)/u\in J\},\qquad
 R_N(J)=\operatorname{Tr} p_{u,J}(\widetilde T^{m})-p_{u,J}(1).
$$
The polynomial has no constant term, so these are finite linear combinations of blank traces plus a known subtraction. Then
$$
                r_k(x)=\inf_{J\ni x}\liminf_N R_N(J),\qquad x>0.    \tag{9}
$$
With projected traces on $\mathcal L_N$ directly, omit the vacuum subtraction.

Indeed the vacuum error is at most $u(1-\alpha^m)\le um\epsilon=o(1)$ by coupling Bernoulli trials. For a nonvacuum eigenvalue of $X_N$ denoted by $z$, the polynomial is evaluated at $y=\alpha^m z^{ma}$, uniformly close to $z$. Fix relatively open intervals $I,J,U$ with $x\in I$, $\overline I\subset J$, $\overline J\subset U$, and positive separation from the respective relative complements. On $I$ the reading per mode is at least $1-o(1)$ by binomial concentration. Off $U$ it is at most $2u y e^{-c u}$ for some $c>0$ depending on the buffers. In fact at least one success is needed. Designate a successful trial by a union bound over the $u$ positions, condition on that trial, and apply the two-sided Hoeffding inequality to the remaining $u-1$ trials, whose proportion must differ from $y$ by a fixed positive amount for large $u$. Summing this bound costs at most $2u e^{B-cu}=o(1)$ since $\operatorname{Tr}\widetilde T^m\le e^B$ and $u/(1+B)\to\infty$. The factor $y$ is essential with infinitely many modes. Thus $R_N(J)$ lies between $(1-o(1))\dim{\bf1}_I(X_N)\mathcal L_N-o(1)$ and $\dim{\bf1}_U(X_N)\mathcal L_N+o(1)$. Shrink the nested neighborhoods to prove (9). No rank at $x=0$ is needed.

## 6. A Wilson bound for the period budget

Use probability Haar measure, the four-dimensional Wilson weight $\exp[-b(1-h(U_p))]$ with $h(U)=\operatorname{ReTr}(U)/d_0$ in a fixed faithful unitary representation of a compact simple group, $b>0$. Take three periodic spatial sides of length at least three, with $V$ spatial sites. For slice links $U,U'$ the transfer kernel is
$$
 S_0(U,U')=W(U)^{1/2} R(U,U') W(U')^{1/2},\qquad
 R=e^{-3bV}\int\exp\left(b\sum_{e=xy}h(U_e g_y U_e'{}^* g_x^*)\right)\prod_x dg_x ,
$$
where $W$ is the product of the spatial weights and the $3V$ oriented edges are counted once. This is the standard gauge average of temporal convolution, with half spatial weights. Expanding $\exp(bh)$ in powers of characters of the representation and its conjugate gives positive semidefinite convolution. Gauge averaging is an orthogonal projection commuting with that convolution. Multiplication on both sides by $W^{1/2}$ preserves positivity. Hence the continuous positive semidefinite kernel on the compact space is trace class with trace the diagonal integral. Strict pointwise positivity gives a simple positive leading vector by the maximum principle for the top eigenfunction (taking absolute values strictly improves a sign-changing real maximizer). It is gauge invariant. The physical transfer has the same nonzero spectrum. Integrating around the time direction gives the periodic traces, with reflected conjugate slabs as adjoints. The $6V$ effective face factors give $e^{-12bV}\le S_0(U,U')\le1$, so the constant test function and the trace bound give $B=12bV$ in (7).

Here is a better separation input than the minimum of that full kernel. Define
$$
 L_6(b)=\int_{G^6}\log\left(\int_G e^{b\sum_{j=1}^6 h(g H_j)}\,dg\right)\prod_j dH_j.
$$
For any independent vertex set $D$ in the spatial torus one can take
$$
          q=\min\{1/2,\exp(-3bV+|D|L_6(b))\}.                       \tag{10}
$$
Taking $D$ empty gives an elementary version. In general $0\le L_6(b)\le6b$. Integrate the spins at $D$ first. For fixed outside spins the star integrals factor. Each has the form inside the logarithm by cyclicity and $h(g^*)=h(g)$. The six neighbors of a vertex are distinct, and each $H_j$ is an independent Haar translate or inverse translate under the remaining **product** integration. Different stars need not be independent. Jensen applied to the exponential of the sum of their logarithms gives the lower bound $R\ge\exp(-3bV+|D|L_6(b))$. Terms from edges with both ends outside $D$ have nonnegative expected $h$, since Haar averaging the representation gives its invariant projection. This also proves $L_6\ge0$. Always $R\le1$.

The Markov kernel obtained by conjugating $T$ with its strictly positive ground function has rows proportional in $U'$ to $R(U,U') W(U')^{1/2}\Omega(U')$. Each row therefore dominates $q$ times the **same** probability with density proportional to $W^{1/2}\Omega$. Subtract this common part. The oscillation of every real continuous function contracts by a factor at most $1-q$. Every nonzero nonleading eigenvalue has a real continuous eigenfunction after conjugation with nonzero oscillation, proving (7). This argument removes the spatial weights from the separation cost.

**Explicit example.** On an even torus $|D|=V/2$ is possible. For defining $SU(2)$,
$$
  L_6(b)\ \ge\ (b-1/2)\sqrt{216/51}+\log(8/(3\pi^3))-\tfrac32\log b
                   \qquad(b\ge1).                                  \tag{11}
$$
In unit quaternion coordinates the exponent divided by $b$ is a scalar product with a sum of six independent uniform unit vectors in $\mathbb R^4$. If its length is $Y$, then $\mathbb E Y^2=6$, $\mathbb E Y^4=36+4\binom62/4=51$ by independence and symmetry. Hölder gives $\mathbb E Y\ge6^{3/2}/\sqrt{51}$. On the cap of angle $b^{-1/2}$ about the maximizing direction the scalar product is at least $(1-1/(2b))Y$. Its probability is at least $8b^{-3/2}/(3\pi^3)$ by integrating $(2/\pi)\sin^2\theta$ and using $\sin\theta\ge2\theta/\pi$. This proves (11). Its right side can replace $L_6$ in (10) for this case. If $b\to\infty$ and $\log(2+N+K+r_0+\ell+m)=o(bV)$, then (8) may be taken with
$$
       \limsup\frac{\log P}{bV}\le\frac32-\frac14\sqrt{216/51}<1.
$$
This is a sufficient upper bound on the **reading lengths for our construction**. It gives no uniform lower bound in physical units, stability to noise, or efficient evaluation of the traces.

## 7. Staying with the original words at arbitrarily short times

The rank test in §2 permits directions not reached by the prescribed marks when the full complement is used. We give an alternative **sufficient** test that attains exactly the same optimal cost with a prescribed arbitrarily short horizon. It uses the marked cluster measures alone.

**Theorem 4.** Fix any $\delta>0$. Suppose that for each $\mu\in\mathcal C$, with $\tau=\operatorname{tr}(\mu+\nu)$, the densities $A=d\mu/d\tau$ and $B'=d\nu/d\tau$ satisfy
$$
             \operatorname{rank} B'(x)\le\operatorname{rank} A(x)
                         \quad \tau\text{-almost everywhere}.       \tag{12}
$$
Keep $\nu(\{0\})=0$. This includes absolute continuity of $\operatorname{tr}\nu$ with respect to $\operatorname{tr}\mu$. Then (4) is achieved by
$$
               J_N=\sum_{0\le j a_N\le\delta} T_N^j V_N C_{j,N}.  \tag{13}
$$
The coefficients may depend on the mesh and need not be bounded. In particular if for each volume one can select such $\nu_k$ with the desired weak outer limit and $\sup_{\mu\in\mathcal C_k} D^2(\mu,\nu_k)\to0$, the linear-family conclusion holds with short translates. This applies to the diffuse example in §4.

**Proof.** For each cluster separately write $U=\sqrt A$. In the finite factor argument of §2 work inside $\operatorname{ran} U$ pointwise. Condition (12) makes this possible. Thus an optimal factor $W$ of $B'$ can be chosen with range there. All choices can be made measurable. For instance take the polar partial isometry of $U\sqrt{B'}$ using the pseudoinverse on its support, then extend on the unused initial directions of $\operatorname{ran}\sqrt{B'}$ into the remaining directions of $\operatorname{ran}U$ by applying Gram–Schmidt to projected coordinate vectors in fixed order, skipping zeros. Then $W=U C(x)$ with $C=U^\dagger W$, where the dagger is the Moore–Penrose inverse. Truncating $C$ to zero on $\{\|C\|>R\}$ approximates $W$ in $L^2(\tau)$ since $\|W\|_{\rm HS}^2=\operatorname{tr} B'$. Continuous matrix functions approximate each bounded truncation in that norm after multiplication by $U$, since $\|U\|\le1$.

The linear span of $1$ and $x^s$, $0<s<\delta$, is uniformly dense in $C[0,1]$. A finite complex measure annihilating the span has Mellin transform analytic for $\Re s>0$ there (define $0^s=0$). Its transform vanishes on the indicated real interval, hence at every positive integer. Including the constant, polynomial density forces the measure to vanish. The Hahn–Banach and Riesz representation theorems give the assertion.

We may therefore approximate $W$ to arbitrary $L^2$ accuracy by $U F(x)$ with $F$ a finite matrix combination of these powers. The resulting Gram measure $F^*\mu F$ approximates $\nu$ in variation by Cauchy–Schwarz, and the cost $\int\operatorname{tr}((F-I)^*d\mu(F-I))$ approximates $D^2(\mu,\nu)$. For a fixed $F$ its cost and finitely many output moments are continuous in the input measure for the weak topology. Given stage $l$, require errors strictly below $1/l$ in powers $0,\ldots,l$ and cost strictly below the supremum in (4) plus $1/l$. These conditions for suitable filters give an open cover of the compact cluster set. Use finitely many filters and, if necessary, first impose half the tolerances. Eventually every input $M_N$ lies in the finite union, since otherwise a subsequence outside would have a cluster there. For each of the finitely many positive powers used, replacing $s$ by $a_N\lfloor s/a_N\rfloor$ changes the function uniformly by $o(1)$ on $[0,1]$. Keep constants unchanged. The rounded filters give (13). Taking increasing stage thresholds and using the zero-time argument proves the assertion. This is a full-sequence construction although the filter at a given stage can vary between meshes.

For a separation of the two allowed classes, keep two distinct available scalar levels at every mesh but prescribe a column supported alternately on just one of them. Formula (4) permits a target on their union. No translates of that column can alone attain a nonzero common inner measure, since every such measure would have to be supported on both disjoint singletons. Conversely (12) is not necessary for unrestricted coefficients in (13). A column of size $1/N$ on a fixed level can be multiplied by $N$.

## 8. What direct microscopic comparison gives at zero additional time

There is a shorter-period estimate available before the potentially costly procedure of §5. We spell out its limitation. Take the hypotheses of [#9907, W1 and the Gaussian comparison in W4–W5](https://github.com/OpenRSI-Foundation/physics-commons/issues/9907), based on [Yu and Qian, #4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762). In particular $L=\lfloor b^{1/28}\rfloor$ tends to infinity, all sides are at least $2L$, and each summand is a gauge-invariant polynomial of bounded coefficients and fixed degree in a fixed number of independently translated microscopic patches of transported $\sqrt b(U_p-I)$ of fixed shapes, with the invariance at the separate bases required there. For every term used below the **whole** unwrapped reflected product, including paths and intervening time, must have width at most half the periodic time length $M$. Write $e_d=(\log L)^{(d+1)/2}/\sqrt L$.

For marks of degrees at most $d_i,d_j$ and sums of absolute coefficients $s_i,s_j$, the vacuum pairing at extra time $n$ is
$$
 \langle\Omega,A_i^*T^{2\ell+n} A_j\Omega\rangle
 -\overline{\langle\Omega,A_i\Omega\rangle}\langle\Omega,A_j\Omega\rangle .
$$
Its discrepancy from the periodic measurement of the same pair minus the product of periodic means is at most
$$
           C s_i s_j(e_{d_i+d_j}+e_{d_i}+e_{d_j}).                  \tag{14}
$$
Indeed W1 between vacuum vectors bounds the joint discrepancy term by term, also at $n=0$. Use the same estimate for each single mark, whose mean per summand is bounded by the polynomial Gaussian comparison, and expand the product of means. A scalar multiple of the empty slab cancels from the connected readings. All other subtractions must be charged. With a common width the off-diagonal reading can also be extracted by summing the readings for $A_i+zA_j$ against $\bar z/4$ over $z=1,-1,i,-i$.

**A vanishing class.** For the spatial 12-plaquette mark $X=b(1-h(U_{12}))$, a quadratic polynomial in the scaled coordinates, consider a sum of translated such marks with absolute coefficient sum $s$. Assume every reflected pair contributing to the norm has circular time separation at least $v\ge1$ and meets the width condition above. Then
$$
                  \|V\|^2\le C s^2(e_4+v^{-2}).                    \tag{15}
$$
To see this, in the periodic Gaussian comparison before replacing the torus sums by integrals, the connected quadratic expectation per pair is $(\dim G/2)|C_M(y,t)|^2$ by Gaussian contraction, with error $O(e_4)$ in the Wilson comparison. The one-color covariance is the Fourier sum with multiplier $(Q_1+Q_2)/\sum_{\nu=1}^4 Q_\nu$, $Q_i=4\sin^2(p_i/2)$, zero at zero. At spatial momentum zero the numerator contributes nothing. At any other spatial momentum define $\cosh w=1+(Q_1+Q_2+Q_3)/2$. The temporal Fourier average is
$$
 \frac{Q_1+Q_2}{2\sinh w}
        \frac{e^{-tw}+e^{-(M-t)w}}{1-e^{-Mw}},\qquad 0\le t\le M .
$$
This follows by periodizing $e^{-|t|w}/(2\sinh w)$, the inverse of the one-dimensional massive difference operator. The first ratio is bounded by $Cw$, and the other by $2e^{-vw}+2/(e^{Mw}-1)$. The product is $O(1/v+1/M)$, uniformly in spatial momentum, so the normalized spatial sum with any spatial phase obeys the same bound. Apply (14) and sum absolute values. In particular with diverging reflected separation and bounded $s$ these columns have zero limiting norm. A fixed positive physical buffer gives such a separation when the period has the required room.

For comparison, a dimension-four scaling $a^4\sum_x f(ax)a^{-4}(X_x-c)$ in a fixed physical four-dimensional support with a nonzero smooth test has $s$ of order $a^{-4}$. On $b\asymp\log(1/a)$ the upper estimate in (14) for a pair of these sums grows. It gives no small error. This example illustrates the absolute cost and does not identify the actual renormalized YM-D15 family. Cancellations beyond this bound are possible.

## 9. Comparison and open inputs

The normalized transfer setup and question about the order of limits follow [YM-E9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E9/). Earlier contributions [#6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341), [Haoyu Sun, #7253](https://github.com/OpenRSI-Foundation/physics-commons/issues/7253) and [#9844](https://github.com/OpenRSI-Foundation/physics-commons/issues/9844) give sufficient routes including majority, separated traces and a four-mark variance test for finite tables. This paper gives an optimal-cost formula and a necessity and sufficiency result with a specified class of corrections. It covers diffuse targets and no lower bound on thermal purity is assumed. Short translates have the extra sufficient test (12). We make no assertion that the old finite-period inputs alone determine the new tests. The periods here can grow with the regulator and an explicit separation bound, consistent with the obstruction for general transfers in #9844 §9.

The factor distance is classical. See [Bhatia, Jain and Lim](https://arxiv.org/abs/1712.01504) for the matrix version and [Monsaingeon and Vorotnikov](https://arxiv.org/abs/2007.09042) for the Hellinger geometry of matrix measures. The proof uses these ideas to deal with varying ambient multiplicities and the order of the two limits. Chebyshev edge amplification also appears in [#9908](https://github.com/OpenRSI-Foundation/physics-commons/issues/9908) for gap resolution. Here a trace quotient extracts marked vacuum pairings and a separate family of positive window polynomials counts persistent ranks. The Wilson kernel and short-period inputs are related to [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762) and [#9907](https://github.com/OpenRSI-Foundation/physics-commons/issues/9907) as specified in §§6 and 8.

The actual common phase, tight control at zero time after physical normalization, convergence of the joint cluster data and the required persistence or dominance for the physical columns are outstanding. A verified nonzero matched total family and uniqueness would still be needed. YM-E9 and PC-141 remain open.
