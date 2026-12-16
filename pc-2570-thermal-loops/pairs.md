# A separating observation using disjoint spin pairs

Part of [the proposed proof](proof.md). Use the plane Ising measure, choosing plus when needed. Set \(p=1-e^{-2\beta}\), and write \(\phi\) for the plane FK measure with \(q=2\). Distances in P1–P3 are in lattice units. Rounding and fixed factors in box sizes are harmless. All scales used in the bounds are at most a small constant times the characteristic length \(L(p)\). We take the physical test square sufficiently small once and for all. Constants below are independent of the mesh.

## P1. Plane FK inputs

For an event \(A\) on bonds of a square of radius \(u\), conditioning on the edges outside the concentric square of radius \(w\ge 2u\) gives
\[
 |\phi(A\mid\mathrm{outside})-\phi(A)|\le C(u/w)\phi(A)
 \quad\text{almost surely}. \tag{P1}
\]
This follows from Duminil-Copin–Manolescu (DCM), Theorem 1.6(ii),(iii),(v), and the Ising rate \(\Delta_{p_c}(u)\asymp1/u\). Indeed their ratio estimate is for arbitrary exterior events. It therefore gives the conditional bound, and it can be integrated against any exterior-measurable random variable at the cost of its first absolute moment. It applies on every realizable finite exterior wiring of a box. Force a finite set of exterior open paths realizing that wiring and close the other outgoing edges. This realizes the finite-box law by domain Markov. In particular it applies to wirings obtained by deleting other boxes from the exterior.

For arms write \(\pi_1(u)\) for a one-arm probability out to \(u\), and \(\pi_4(u,w)\) for the alternating primal/dual four-arm probability across an annulus. We use
\[
 \pi_1(u)\le C u^{-1/8},\qquad
 \pi_4(u,w)\le C (u/w)^{1+\theta}\quad(\theta>0). \tag{P2}
\]
Use critical one-arm decay and DCM Theorem 1.4 for the first, and arm quasi-multiplicativity below \(L(p)\) and Theorem 1.6(iv) for the second. Equivalently one can use four-arm stability and the strict inequality of the critical exponent with one. See [sources.md](sources.md). For events in two disjoint, well-separated boxes the joint upper bound by a constant times the product follows from (P1) at fixed ratio. The same applies to a small inner event and another event in a buffered exterior annulus. We always leave constant-factor gaps for these applications.

## P2. Two small boxes and a product of mixing rates

For arbitrary bond events \(A,B\) on boxes of radii \(u,v\) respectively, at center distance \(d\ge 100\max(u,v)\), we claim
\[
 |\mathrm{Cov}_\phi(1_A,1_B)|\le C\phi(A)\phi(B)\frac{uv}{d^2}. \tag{P3}
\]
We give an argument to keep the factors \(\phi(A)\phi(B)\) even for rare nonmonotone events.

Condition on all edges outside a box of radius \(\lfloor d/8\rfloor\) about the center of \(B\). Boundary conventions may put a border of width one on either side. The conditional probability \(Y\) of \(B\) is a function only of the partition of that box's boundary induced by exterior open connections. Also \(A\) is exterior-measurable. Let \(Y_w\) be the same function of the partition obtained by suppressing exterior connections through the square of radius \(w\) about the center of \(A\), for instance by closing all exterior edges incident to that square. Then
\[
 |Y-\phi(B)|,\ |Y_w-\phi(B)|\le C(v/d)\phi(B).
\]
This uses (P1) for each resulting partition. Take \(w\) dyadic from \(w_0\) of order \(4u\) to \(w_J\) of order \(d/16\). In the case of bounded \(d/u\) apply (P1) to \(B\) directly with \(A\) exterior, absorbing the bounded \(d/u\). Otherwise choose the endpoints with \(4u\le w_0\le8u\) and \(d/32\le w_J\le d/16\).

The difference \(Y_w-Y_{2w}\) is measurable outside radius \(w\) about \(A\), and is zero unless there are four alternating arms there across an annulus from \(3w\) to \(d/3\), with probability bounded by \(C(w/d)^{1+\theta}\). To justify the implication, an altered partition must merge at least two distinct exterior clusters of the boundary of the \(B\)-box when some deleted edges are put back. Before putting them back both clusters have paths from that boundary to the deletion zone outside radius \(2w\). In the untouched annulus these are two disconnected open traversals. Between them on **each** of the two sides is a dual closed-edge traversal, by planar rectangle duality after cutting along the open paths. One may shrink the annulus by a fixed factor to remove contact with the cut boundaries. This is the same implication for \(Y-Y_{w_0}\) with \(w_0\) in place of \(2w\). If the radii are comparable the probability bound is understood with an enlarged constant. All arm witnesses here are events of the original edges in an untouched annulus.

Telescope \(\mathbb E[(1_A-\phi(A))Y]\). The term with \(Y_{w_J}-\phi(B)\) is bounded by (P1) times \(C(v/d)\phi(B)\). The differences cost at most
\[
 C\phi(A)\phi(B)\frac vd
 \sum_{w}\frac uw (w/d)^{1+\theta}
 \le C'\phi(A)\phi(B)\frac vd\frac ud.
\]
For the innermost \(Y-Y_{w_0}\), which need not be exterior measurable, use \(|1_A-\phi(A)|\le 1_A+\phi(A)\) and (P1) to multiply the four-arm probability by \(C\phi(A)\). Its contribution also satisfies (P3). This proves the claim. For two distinct individual bonds the Edwards–Sokal identity
\(\mathrm{Cov}(\epsilon_e,\epsilon_f)=4p^{-2}\mathrm{Cov}(\omega_e,\omega_f)\)
then gives the plane energy upper bound used in [grid.md](grid.md).

## P3. Two spin pairs

Let \(x_i,y_i\) be the two sites of pair \(i=1,2\), separated within each pair by a distance comparable to \(r\ge1\). Take pair centers at distance \(d\gg r\). We prove
\[
 |\mathrm{Cov}(\sigma_{x_1}\sigma_{y_1},\sigma_{x_2}\sigma_{y_2})|
 \le C r^{-1/2}(r/d)^2. \tag{P4}
\]
The constants can depend on the fixed pair geometry. We give details because connectivity of a pair is not a local event.

Write \(C_i\) for connection in the whole plane. Let \(R\) be a large dyadic multiple of \(r\) between \(d/4096\) and \(d/2048\). We can assume \(d/r\) large enough for this choice. Let \(C_i^{\rm in}\) denote connection inside the radius-\(R\) box about the pair. Expand \(1_{C_i^{\rm in}}\) as the disjoint sum of indicators \(A_{i,u}\) of first connection by dyadic radius \(u\le R\), starting with a box of radius a fixed large multiple of \(r\). Then
\[
 \phi(A_{i,u})\le C r^{-1/4}(r/u)^{1+\theta},\qquad
 \sum_u u\,\phi(A_{i,u})\le C r^{3/4}. \tag{P5}
\]
Indeed each point has an open arm to a small constant times \(r\) in its own disjoint neighborhood. For the later scales, failure to connect in the half-sized box followed by connection requires two disconnected open traversals from a large multiple of \(r\) to a fixed fraction of \(u\), hence the four arms of P2. Use (P1) with buffers and (P2). For the first bounded number of scales just use the two one-arm bounds. Moreover the tail \(T_i=C_i\setminus C_i^{\rm in}\) is contained in a **local** witness \(D_i\) in the radius-\(R\) box, consisting of these two short arms and the four arms to a fraction of \(R\), so
\[
 \phi(D_i)\le C r^{-1/4}(r/d)^{1+\theta}. \tag{P6}
\]
The witness is needed even though the tail event may depend on distant edges.

The two inner sums have covariance bounded as in (P4) by (P3) and (P5). The tail-tail covariance satisfies the same bound by (P6) and separation of the witnesses. For a mixed term \(A=A_{1,u}\) against \(T_2\), one needs
\[
 |\mathrm{Cov}(1_A,1_{T_2})|\le C\phi(A)\phi(D_2)u/d. \tag{P7}
\]
Use exactly the deletion radii about pair 1 from P2. Now the function to telescope is the indicator that pair 2 connects in the plane with the specified deletion, but not inside its radius-\(R\) box. Every such indicator is bounded by \(1_{D_2}\). A change requires two distinct open paths from pair 2 to the deleted zone disconnected without those edges. Hence each difference is bounded by \(1_{D_2}\) times the four-arm witness about pair 1, with outer radius reduced, say to \(d/4\). The latter event and \(D_2\) have joint probability at most \(C\phi(D_2)(w/d)^{1+\theta}\) by (P1). Thus the outer term costs \(C\phi(A)\phi(D_2)u/d\), the exterior differences sum by the same geometric series as in P2, and the innermost term uses (P1) to separate \(A\) from both witnesses together. This proves (P7). Sum with (P5) and use (P6), then interchange the pairs.

Finally, after cluster coloring, the expectation of the four-spin product counts \(C_1\cap C_2\) and the two possibilities of *distinct* clusters matching sites across pairs. Each crossed case requires \(D_1\cap D_2\), since the two sites in each box are disconnected and both reach the other box. This argument also holds for the plus plane state. All finite clusters must have even counts and then the unique infinite cluster, if present, has even count too. The additional probability is bounded by (P6) squared up to a constant. This proves (P4).

## P4. The signed logarithmic term in the plane mean

Here all distances are physical. Denote the spin two-point scaling function, with the factor \(\delta^{-1/4}\) included, by \(G_\lambda(z)\) at displacement \(z\ne0\). The plane two-point formula of Wu–McCoy–Tracy–Barouch, also derived in Park, gives for small \(|z|\)
\[
 G_\lambda(z)=c_0 |z|^{-1/4}
 \left(1+\operatorname{sgn}(\lambda)\frac{t}{2}\log(1/t)(1+o(1))\right),
 \qquad t=\kappa|\lambda|\,|z|,\quad\kappa>0. \tag{P8}
\]
Here \(G_0(z)=c_0 |z|^{-1/4}\). The positive mass conversion \(\kappa\) depends on the common lattice convention. We do not use its value.

For precision we derive the needed correction from the plane formula, without assuming that a leading power asymptotic can be differentiated. Use the variable of Bothner–Warner (1.1)–(1.5), with integrable-system parameters \(\nu=0\) and \(1/\pi\), distinct from our thermal parameter. Up to a positive factor independent of \(t\), \(G_\lambda(z)|z|^{1/4}\) is
\[
 t^{1/4}\exp\left\{\frac14\int_t^\infty
   (\sinh^2\psi(s)-\psi'(s)^2)s\,ds\right\}
 \begin{cases}\cosh(\psi(t)/2),&\lambda>0,\\
               \sinh(\psi(t)/2),&\lambda<0 .
 \end{cases}
\]
The positive decaying solution obeys \(\psi''+\psi'/t=\tfrac12\sinh(2\psi)\). The common nonzero critical leading normalization and the positive full-plane branch are part of the short-distance matching of the plane formula. The cosh branch is the ordered one.

Put \(x=-\log t,\ y(x)=\psi(e^{-x}),\ f=y-x\). Then
\[
 y''=f''=(e^{2f}-e^{-4x-2f})/4.
\]
The positive large-\(t\) asymptotics and convexity give \(y>0,y'>0\) and \(y'\) increasing. Its limit cannot exceed one. Otherwise \(f\) eventually grows at least linearly and \(f''\ge e^{2f}/8\) would force finite-\(x\) blow-up by integrating after multiplication by \(f'\). If the limit were \(p<1\), the logarithmic growth rate in \(x\) of the displayed scaled expression would be \(-1/4-p^2/4+p/2<0\), since \(e^{2f}\to0\) and \(y\to\infty\). This contradicts the nonzero critical normalization. Hence \(y'\uparrow1\), and \(f\downarrow-\infty\) since a finite limit would keep \(f''\) positive away from zero.

The derivative of \(f'^2-e^{2f}/4\) is \(-f'e^{-4x-2f}/2=O(e^{-2x})\). The difference tends to zero, hence is itself \(O(e^{-2x})\). As \(f=o(x)\) and \(f'<0\), this gives \((e^{-f})'=1/2+o(1)\), or \(e^{-y}\sim t\log(1/t)/2\). Remove the factor \(1\pm e^{-y}\) from the scaled expression. The logarithmic derivative of what remains is
\[
 \tfrac14\{-f'^2+e^{2f}/4-e^{-2x}/2+e^{-4x-2f}/4\}=O(e^{-2x}).
\]
Thus the common factor differs from its limiting value by \(O(t^2)\). This proves (P8) with opposite nonzero signs, which is stronger than using only the critical power or the ratio between branches.

## P5. Passing a separating test to limits

Take two fixed smooth nonnegative bumps \(a,b_1\), each nonzero, in two separated subdisks of the unit cell. Tile a fixed smaller square inside \(V\) by squares of side \(s\) in a dyadic sequence. For a cell of origin \(z\) use \(a_z(x)=a((x-z)/s)\) and similarly \(b_{1,z}\). Define
\[
 X_{z,s}^\delta=s^{-15/4} M_\delta(a_z)M_\delta(b_{1,z}),
 \qquad Z_s^\delta=\sum_z X_{z,s}^\delta .
\]
At fixed \(s\) all first moments converge by the plane formula, or by dominated convergence on cell pairs using (P2) and the two short arms. For each cell the limiting critical mean is the same constant
\(A=\int a(u)b_1(v)c_0|u-v|^{-1/4}\,du\,dv\).
By (P8) the thermal mean differs by
\[
 \lambda B s\log(1/s)(1+o(1)),\qquad
 B=\tfrac12 c_0\kappa\int a(u)b_1(v)|u-v|^{3/4}\,du\,dv>0.
\]
Here \(\lambda\) is fixed and \(s\to0\) **after** the lattice limit.

The second moment of a cell variable is bounded uniformly for \(\delta\le s\) by the Lebowitz four-spin inequality and the two-point bound \(C(1+|x-y|/\delta)^{-1/4}\). Indeed summing each pair over a cell costs \(O((s/\delta)^{15/4})\), and there are three pairings. One can take the zero-field free exhaustion of the plane, since its even moments are the same as in the plus state. Equivalently the FK plane measure is unique and the single possible infinite cluster has even parity whenever every finite cluster does. For cells at distance \(\ell s\) with \(\ell\) large, (P4) summed over four sites gives covariance bounded by \(C/\ell^2\), using \(r\asymp s/\delta\). Bounded \(\ell\) uses the second moment. Hence if \(n_s\asymp s^{-2}\) is the cell count,
\[
 {\rm Var}(Z_s^\delta)\le C n_s(1+\log(1/s)).
\]
The finite number of lattice spacings at which a chosen test is unresolved are irrelevant. These bounds give tightness of the individual masses at fixed scale and uniform integrability of their products. In any joint limit of the countable list, means therefore pass to the limit and the same centered variance upper bound holds by lower semicontinuity. There is no need for convergence of the thermal four-point function.

Use the statistic
\[
 \frac{Z_s/n_s-A}{s\log(1/s)}.
\]
Its mean tends to zero at criticality and to \(\lambda B\ne0\) off criticality, with variance \(O(1/\log(1/s))\). Take the dyadic levels \(k^2\), so \(s={\rm const}\cdot 2^{-k^2}\). Chebyshev and Borel–Cantelli give the asserted almost sure limits. The event that the statistic tends to zero depends only on countably many products. This proves the pairs lemma.
