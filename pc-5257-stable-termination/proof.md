# When can a nonlinear photonic bulk have a robustly stable boundary?

**PC-5257.** Consider two-dimensional Hamiltonian lattices in the rotating frame of the applied coherent drive. For this class we give a decision for existence of a strongly stable termination, the protected flow at such terminations, and a separate stability test on an actual cut. The two decisions differ. A flat band of the other metric sign, even with zero Chern number, can prevent *every* strongly stable termination. We also construct a Kerr phase with a nonuniform relaxed boundary, a protected channel and a nonlinear small-perturbation bound.

## 1. Question, model and answer

The question about genuinely nonlinear phases raised in [Jalali Mehrabad et al.](https://arxiv.org/abs/2305.16528), in the nonlinear photonics discussion, has several readings. We answer the stationary-state **excitation** question in [PC-5257](https://openrsi.foundation/openrsi-physics/commons/p/PC-005257/). The observable is signed edge flow of small signals in a bulk frequency gap. Strong stability below concerns evolution on the entire half-plane. No assumption of a fixed intensity at the edge is made.

Let the complex amplitude obey $i\dot u=\partial_{\bar u}{\cal E}$ for a real, time-independent, finite-range energy in this frame, with bounded local derivatives through order three near the profile. Examples have ordinary Hermitian hopping, onsite $V_j(|u_j|^2)$, and coherent sources. Phase-sensitive quadratic couplers are allowed. For a stationary profile the linearization on the doubled fluctuation $(\xi,\bar\xi)$ is
$$
 i\dot \Xi=L\Xi,\quad L=JH,\quad J=\operatorname{diag}(I,-I),\qquad
 H=\begin{pmatrix}D&B\\\bar B&\bar D\end{pmatrix},\quad D=D^*,\quad B=B^T.
$$
Bars denote position-space conjugation. For the onsite term, the two entries contributed to $D,B$ are $V'_j+|u_j|^2 V''_j,u_j^2 V''_j$. Write $C$ for conjugation followed by exchange of copies. Then $CHC=H,\ CJC=-J$. Work on complex $\ell^2$, with physical initial data fixed by $C$. Complexification preserves the group bound, and a growing complex eigenmode entails growth for some physical initial datum by decomposition into its two real parts relative to $C$.

* The bulk has finitely many orbitals per periodic cell of $\mathbb Z^2$. A supercell can contain a varying intensity. Cut to $x\ge0$ with $y\in\mathbb Z$. An actual edge profile must be stationary, with bounded Hessian coefficients tending to their bulk values uniformly in $y$ at large depth. No edge periodicity is needed except for a momentum plot.
* A **strongly stable** Hessian has $\sup_{t\in\mathbb R}\|\exp(-itL)\|<\infty$ and there is a single $\epsilon>0$ such that no Hermitian, $C$-real change of $H$ of norm below $\epsilon$ supported on finitely many sites induces an exponentially growing eigenmode. There is no fixed bound on the number, depth or range of those sites. This tests even defects breaking translation symmetry. A quadratic change centered at the stationary profile is allowed, including its compensating linear source. No gain or loss term is added. The positive implication will give a uniform group bound even for sufficiently small extended Hessian changes.
* For the **existence** question we can engineer arbitrary ordinary and phase-sensitive quadratic terms of finite range in a finite strip and change sources there. We hold the bulk, the cell and the cut direction fixed. We require a strongly stable bulk. This excludes free phase zero modes. In a device restricted to a smaller set of couplings, the obstruction and tests still apply under the stated strong stability objective, but feasibility in that smaller set needs separate verification.

Here is the bulk algorithm. Construct the two spectral parts of $L$ of positive and negative metric sign as in Sections 2–3. Normalize them by a canonical change of coordinates. The positive-sign block is a Hermitian symbol $A(k)$. Put
$$
 S=\bigcup_{k\in\mathbb T^2}\sigma(A(k)),\qquad
 c(E)=\mathrm{Ch}_1\big({\bf1}_{(-\infty,E)}(A)\big),\qquad E\notin S.
$$
The other block has spectrum $-S$, disjoint from $S$. Sign always means metric sign, independently of the sign of frequency. Chern numbers are evaluated on the oriented Brillouin torus, for instance by integrating $\operatorname{tr} P[\partial_1P,\partial_2P]/(2\pi i)$ with consistent orientation.

**Theorem.**

1. There is a strongly stable termination if and only if $c(E)=0$ for **every $E\in -S$**. Equivalently group the positive-sign bands by the cuts made by $-S$ on the frequency line. Each group must have total Chern number zero. This tests internal gaps of one sign even at energies occupied in the full bulk.
2. For a specified edge use the actual Hessian. Strong stability is equivalent to the existence of a real odd polynomial $p$ and $\eta>0$ with $Jp(L_e)\ge\eta I$. For every such edge the flow of the positive part at $E\notin S$ equals $c(E)$, up to the orientation convention. The negative part is obtained by particle-hole reflection. In a common bulk gap a nonzero index forces edge spectrum there and protects the net crossing count for periodic edges. Here prediction means forced net flow. Zero flow allows accidental pairs.
3. If the test in part 1 fails, every cut either lacks a bounded unperturbed evolution or admits exponentially destabilizing, arbitrarily small, finite-site changes of the stated kind. A bounded spectrum of real frequencies computed for one ribbon cannot certify robust stability.

These are necessary and sufficient statements for the specified questions within the class. They do not address all-frequency nonlinear motion, soliton continuation or lasing thresholds.

## 2. Stability, including the finite-support converse

We give the operator argument since a fiberwise Krein test might miss resonances between different momenta. For a bounded finite-range $H$ as above (bulk or half-space), the following condition is equivalent to strong stability.

There is a bounded direct sum into invariant subspaces ${\cal M}_\pm$, mutually orthogonal for $[v,w]=v^*Jw$, with $\pm[v,v]\ge a\|v\|^2$ on the corresponding subspace for a common $a>0$. Their restricted spectra are real and disjoint.

First, the group bound $M$ gives an invariant positive metric. Average $U(t)^*U(t)$ on $[-T,T]$, where $U(t)=\exp(-itL)$. Take a weak operator limit along a subsequence. The bounds $M^{-2}I\le G\le M^2I$ follow using inverse times. Shifting the interval by a fixed amount changes the average by a norm tending to zero. Thus $L^*G=GL$. Then $G^{1/2}LG^{-1/2}$ is Hermitian and commutes with the invertible Hermitian $G^{-1/2}JG^{-1/2}$, by $L^*J=JL$. Pull back the positive and negative spectral spaces of the latter. They satisfy the decomposition above except possibly disjointness. On each space $L$ is self-adjoint in the equivalent norm from $\pm J$.

Suppose both restricted spectra contain $\omega\ne0$. Choose approximate eigenvectors of the restrictions at this real frequency, normalized in the two signed norms. Their norms are bounded, their mutual $J$-product is zero. Approximate them in norm by finite-site vectors $e,f$ with errors tending to zero. The real positive root of $[e+tf,e+tf]=0$ tends to one. Normalize $z=e+tf$ to ordinary norm one. The denominator stays away from zero by the bounded decomposition. Then $[z,z]=0$ exactly and $(L-\omega)z=o(1)$. The columns $z,Cz$ have uniformly bounded two-column inverse on their span: apply $L+\omega$ to their linear combination to isolate $2\omega z$ times the first coefficient up to vanishing errors, and use $L-\omega$ for the second.

For $\epsilon\downarrow0$, prescribe
$$
 Rz=y=(\omega+i\epsilon)Jz-Hz,\qquad R(Cz)=Cy,
$$
and set $R=0$ on the orthogonal complement of the column span, with projection $P$ onto that span. Its norm tends to zero. Its compression is Hermitian: the diagonal pairings are real by neutrality, and $z^*Cy=y^*Cz$ by conjugation symmetry. Consequently
$$
 \Delta=R+R^*-PRP
$$
is Hermitian, commutes with $C$, agrees with $R$ on the span, and has finite support (use finite propagation of $H$). Now $J(H+\Delta)z=(\omega+i\epsilon)z$. At frequency zero take a unit approximate zero vector of finite support and its $C$-real or $C$-imaginary part of larger norm, renormalizing to a $C$-fixed unit vector. It is neutral by $CJC=-J$, and $i\epsilon Jz-Hz$ is $C$-fixed. The same extension on a single column works. This proves the converse, including contacts only in continuous spectrum.

With disjoint spectra the two projections are Riesz projections. Their signs determine them uniquely: spectral projections on either side in any other definite decomposition agree on each component of a common refinement, since a nonzero subspace cannot have both signs. More explicitly the projections commute by resolvent calculus, so their mismatched products vanish. Conjugation exchanges signs at reflected frequencies. The operator $K=P_+-P_-$ satisfies $JK\ge aI/2$ by the decomposition. Approximate the sign label on the real spectral union by real polynomials, antisymmetrizing under reflection. Functional calculus in the equivalent self-adjoint representation gives $Jp(L)\ge\eta I$ for sufficiently close approximation.

Conversely $Jp(L)$ is a positive conserved metric, since $L^*J=JL$. It persists under all Hermitian Hessian changes of norm at most $\delta\le1$ when
$$
 \delta\sum_{j\ge1} j |p_j|(\|L\|+1)^{j-1}<\eta.
$$
This follows by telescoping powers. The metric bounds give the group bound and exclude growing modes. Also the sign of $p$ separates the two parts in this metric since $J=(Jp(L))p(L)^{-1}$.

**A local certificate.** Set $M_p=Jp(L_e)$ with propagation radius $r$ in max norm and block row sum of norms at most $b$. Form principal boxes of side $W>r$, intersecting the half-plane, from all translations of a square tiling. If every box has lower bound $\mu>2rb/W$, then $M_p\ge(\mu-2rb/W)I$. Average the cut matrices over the $W^2$ shifts. A bond is cut for at most a fraction $2r/W$, and the Schur row and column bound controls the difference. Conversely a genuine positive margin passes this test for sufficiently large $W$. Compute powers before restricting. Periodicity along the edge plus a controlled bulk tail reduces a strict test to finitely many boxes and bulk comparisons. Arbitrary disorder requires a uniform box bound. Profile errors may be charged to the telescoping estimate.

## 3. Reduction with control at infinity

In the original particle and hole coordinates, ${\cal M}_+$ is the graph of a strict contraction $X$. Projection to the first coordinate is injective with closed range by the definite bound, and a missing direction would give a positive vector in its negative orthogonal complement. Likewise ${\cal M}_-$ is the graph over holes of $X^*$, and $C$ interchanges them. Thus the positive operator
$$
 W=\begin{pmatrix}1&X^*\\ X&1\end{pmatrix}
 \operatorname{diag}((1-X^*X)^{-1/2},(1-XX^*)^{-1/2})
$$
is $C$-real and $J$-unitary. These assertions follow by multiplication, using $X f(X^*X)=f(XX^*)X$ and $X^T=X$ from the exchange of graphs. Consequently
$$
 W^{-1}LW=\operatorname{diag}(A,-\bar A),\qquad A=A^*.
$$
The bar in a Bloch representation includes reversal of momentum. In the bulk all the operations are continuous on the torus and smooth for finite-range coefficients with separated spectra. The label $S$ is a compact finite union of intervals, since each ordered eigenvalue is continuous on a connected torus.

Here are details ensuring the edge reduction really lifts the bulk one. Let $T(a)$ compress a periodic continuous matrix symbol to the half-plane. Let ${\cal I}$ be the norm closure of finite propagation matrices whose rows and columns are confined to a finite strip in depth, with arbitrary bounded coefficients along the edge. Matrices $T(a)+D$, $D\in{\cal I}$, form a unital operator $C^*$-algebra. Indeed the product error of two compressions lies in the strip for Laurent polynomials, and follows by norm approximation for continuous symbols. Strip matrices form an ideal there. The norm dominates $\|a\|_\infty$ by moving finite test vectors arbitrarily far into the bulk. This proves closure and gives a quotient map to $a$ with kernel ${\cal I}$. The profile assumption places the edge Hessian in this algebra.

The algebra is inverse closed by the positive functional calculus of $D^*D$ for an invertible element $D$. Thus it contains the separated Riesz projections, the graph $X=(P_+)_{21}((P_+)_{11})^{-1}$ by the graph formula $(P_+)_{11}=(1-X^*X)^{-1}$, and the entire change of coordinates. The quotient preserves the identities and inequalities, hence gives the canonical bulk decomposition by uniqueness. In particular every strongly stable cut supplies a Hermitian lift $A_e$ of $A$, with $S\subset\sigma(A_e)$ and $\sigma(A_e)\cap(-\sigma(A_e))=\varnothing$.

## 4. The index used for the prediction

Here is an argument for the precise Hermitian bulk-edge fact used here. For a continuous switch $q$ from one to zero inside a gap around $E$ in $S$, and **any** Hermitian lift $D$ of $A$, set
$$
 U=\exp(2\pi i q(D)),\qquad {\cal F}=\Pi U\Pi\big|_{\Pi{\cal H}},\qquad \Pi={\bf1}_{y\ge0}.
$$
Since $U-I\in{\cal I}$, $[\Pi,U]$ is compact by finite-strip approximation. Compression against $U^*$ gives an inverse modulo compacts. The Fredholm index is constant under interpolation of lifts, switches in the same gap, and deformations with a maintained gap (take local switches and use continuity). In particular it vanishes if one can leave $E$ out of the lifted spectrum. This also proves invariance for edges lacking a momentum.

For clarity we supply the normalization. This index depends only on the bulk below-cut projection by spectral flattening to $1-2P$ after shifting the cut to zero. It is additive under direct sums and zero for constant bands. On a two-torus complex bundles of fixed rank are classified by the first Chern number: trivialize on the one-skeleton and use the winding of the determinant of the clutching loop of the two-cell. The special unitary part has trivial fundamental group, so this is the only obstruction. For embedded projections of equal rank and Chern number, frame isomorphisms on the ranges and complements give a unitary conjugacy. After adjoining a trivial line, cancel its determinant there. Maps from a two-complex into $SU(n)$ are null homotopic, since $\pi_1=\pi_2=0$ (induct from $SU(2)=S^3$ using the sphere quotients). Thus stabilized projections with equal ranks and Chern numbers are homotopic. Direct sums, stabilization and reflection reduce the magnitude of the multiplier relating the index and the Chern number to a unit generator.

Take the Pauli matrices and
$$
 h_m(k,y)=\sin k\,\sigma_x+\sin y\,\sigma_y+
 (m+\cos k+\cos y)\sigma_z
$$
where $y$ here denotes tangential momentum. At $m=1$ the negative band has Chern magnitude one: the normalized coefficient vector hits the south pole exactly once, transversely at $(\pi,\pi)$, and the Chern integral of a Pauli projection equals the signed degree by direct substitution. Compress in the first direction, writing the forward hopping $T=(\sigma_z-i\sigma_x)/2$ acting on $\xi_{x+1}$, with the missing backward term at $x=0$. The $\sin y\,\sigma_y$ term anticommutes with the rest, so zero requires $\sin y=0$. In the $\sigma_y$ eigenbasis the remaining off-diagonal operators are $1+\cos y$ plus the backward unilateral shift and its adjoint. At $y=0$ both are invertible. At $y=\pi$ the zero mode is simple, supported at $x=0$. Nearby the normalized edge solution is proportional to
$$
 (-(1+\cos y))^x (1,i)^T,\qquad \omega=\sin y ,
$$
by substitution. This is a single transverse crossing.

To see the index in this calculation, the switch can be supported in a sufficiently small energy interval such that only this simple branch contributes to $U-I$, near $\pi$, by compactness and the isolated zero. There $U=I+(\exp(2\pi i q(\omega))-1)P(y)$ for a rank-one projection. Deform $P(y)$ continuously to the fixed projection at $\pi$ over the contributing arc, where the coefficient vanishes at the ends. Compression in $y$ reduces to a scalar circle symbol winding once. Its index has magnitude one by deforming to a unit shift. This proves the formula up to a fixed orientation sign for all the lifts. For periodic edges the same winding counts spectral flow: in the bulk gap a fiber has only discrete eigenvalues of finite multiplicity by compactness of strip terms in that fiber. Subdivide the momentum circle into arcs with finite isolated spectral windows around the crossing level, choosing endpoints of each window in the resolvent. Following the eigenphases in the switch gives their signed passage count, with opposite returns canceling. Equivalently approximate $U-I$ uniformly by a finite normal truncation, polar-correct the resulting invertible matrix, and take the winding of its determinant. Finite-dimensional unitary loops reduce to their determinant by simple connectedness of $SU(n)$. For nontransverse crossings take spectral flow by a small deformation. A nonzero index for a disordered edge asserts a protected spectral obstruction without a claim of ballistic transport.

The two-block description transfers this result to the actual linearized dynamics by bounded similarity. Within a common gap these are edge excitations. For a periodic edge the fiber eigenvectors are square summable in depth, also after transformation, and the reflected sector gives the symmetry partners. If the two signs both required flow at the same frequency, separation would fail. For disordered cuts a Weyl sequence in a common bulk gap cannot escape to arbitrarily large depths: a bulk inverse lifted through compression is an inverse modulo ${\cal I}$, and strip terms kill any sequence losing all mass in every finite strip.

## 5. Obstruction and construction

If $E\in-S$, the reflected part of a strongly stable cut contains it by the quotient property, leaving a gap there in $A_e$. Section 4 forces $c(E)=0$. As one moves a cut through the components of $-S$, consecutive differences give exactly the total Chern numbers of the positive groups between them, using zero at the two infinities.

For sufficiency, write $I_j$ for the closed interval hull of each nonempty positive group, and $P_j$ for its joint projection. These intervals avoid all the reflected intervals. Indeed distinct groups of opposite color occur as disjoint consecutive runs when the real bands of both signs are ordered, and reflection exchanges the colors. Each $P_j$ has a continuous orthonormal frame by the two-cell argument. Combine the frames to a unitary $V$, removing its determinant by rescaling one column by a phase. It is null homotopic as above, also in rank one. A unitary lift $V_e$ exists explicitly: split a path from the identity into finitely many norm-small multiplicative increments, take continuous Hermitian logarithms for their phases, compress each Hermitian generator and exponentiate, preserving the order.

Now $V^*AV=\bigoplus_j A_j$. Set
$$
 D=V_e\big(\bigoplus_j T(A_j)\big)V_e^*.
$$
The two order bounds by the endpoints of $I_j$ survive compression. Thus $\sigma(D)$ avoids $-\sigma(D)$. Lift the positive bulk boost by $W_e=\exp(T(\log W))$. Indeed $J(\log W)J=-\log W$, and the $C$-reality and this identity survive compression. The edge operator
$$
 L_0=W_e\operatorname{diag}(D,-\bar D)W_e^{-1}
$$
has the exact bulk quotient and separated uniformly definite parts. This implies the polynomial certificate by the approximation argument of Section 2, which needs no finite propagation in that direction. Its Hessian $JL_0$ differs from the direct compression of $H$ by an element of ${\cal I}$. Approximate that difference in norm by finite-range finite-strip terms, symmetrized by adjoint and $C$. Stop inside the explicit stability margin of Section 2. This gives a genuine finite-range strongly stable edge, with no change anywhere far from the boundary. At the level of the optical energy, restrict the periodic stationary profile, compensate the missing first variation by sources in the strip and add the selected real quadratic form in the deviations. It has zero first derivative there. These are precisely the allowed couplers and sources. This existence construction does not prescribe the profile selected by an unadjusted device.

## 6. A relaxed Kerr cut and a spectator obstruction

Use the two-component particle Hamiltonian $78I+h_3$ of Section 4, the onsite energy $|u_2|^4$ and the uniform source $-75(0,1)^T$ in the equation. These select $s=(0,1)^T$. At zero source on the zero branch the lower band of $h_3$ is trivial by the positive third coefficient. At $s$ the particle and pairing matrices are
$$
 D=80I+h_1,\quad B=2P_2 ,
$$
where $P_2$ projects onto orbital 2. The intensity varies within a cell. The stationary family $s_\rho=\rho s$ is obtained with source $-(73\rho+2\rho^3)s$. A distinct linear spectator at energy $-\Omega$ may be added at each site, otherwise uncoupled and unexcited.

For the active sector $1\le |h_1|\le3$ in band magnitude by squaring. The doubled Hessian is at least $75I$ and the frequency 80 stays in a gap upon reducing $B$ to zero. In fact the eliminated-hole correction to $D-80I$ has norm bounded by $4/(77+80)$, using $\bar D+80I\ge157I$. Thus the positive-sign Chern magnitude there is one, by the continuous gapped deformation. To justify sign assignment, for a uniformly positive Hessian the Hermitian representative $H^{1/2}JH^{1/2}$ has inverse of norm at most $1/\inf H$ and the metric sign matches the frequency sign. The active intensity-induced gap therefore cannot be followed to the bare central gap with its Chern number unchanged.

For the direct cut **keep the same source**. On profiles constant along the edge write $u=s+\delta$, $N(u)=2|u_2|^2u_2(0,1)^T$. Solve
$$
 78\delta={\bf1}_{x=0}T^*s-h_3^e\delta-(N(s+\delta)-N(s)).
$$
In the norm $\sup_{x\ge0} e^{x/4}|\delta_x|$, the defect is at most one, the linear part on the right has norm at most $3+2+e^{1/4}+e^{-1/4}<8$, and $N$ has Lipschitz bound $6(1.02)^2$ on the ball of radius $0.02$. The fixed-point map after division by 78 contracts and maps that ball into itself. The defect is nonzero. The resulting localized relaxation changes the particle and pairing terms from the compression by at most $4(2\cdot0.02+0.02^2)=0.1616$ and $0.0808$ respectively. The active doubled Hessian still exceeds $74I$.

* With $\Omega=5$ the positive-sign spectrum lies in $\{-5\}\cup[74,\infty)$ and the negative one in its reflection. The edge is strongly stable, with protected flow at 80. Moreover on this uncoupled device there is Lyapunov stability of the stationary profile against sufficiently small physical $\ell^2$ perturbations. Subtract the constant and first variation of the active energy on finitely supported deviations. This relative energy extends to $\ell^2$ by the bounded quadratic form and the cubic and quartic remainder bound $C(\|\xi\|_2^3+\|\xi\|_2^4)$, since $\|\xi\|_\infty\le\|\xi\|_2$. It is conserved by the locally Lipschitz Hamiltonian equation by the chain rule. The positive quadratic bound traps small data by continuity and the spectator separately conserves its norm. This extra nonlinear assertion is for this particular cut.
* With $\Omega=80$ the strongly stable bulk has a flat **negative-sign** frequency 80 between the active positive-sign bands, so $c(80)$ still has magnitude one (the added particle band at $-80$ is trivial). No strongly stable termination exists. The direct cut has bounded evolution since the two systems are decoupled, though its signs are forced to overlap in the full half-plane. An arbitrarily small supported perturbation is then enough by Section 2. This example needs no simultaneous nonzero particle and hole flow in the same common gap. It shows why testing only such common gaps misses a bulk obstruction.

The accompanying code checks two meshes, two finite widths with the original source, and a four-mode illustration of resonance. Those computations are independent sanity checks on the constructions. Infinite-volume conclusions use the arguments above.

## 7. Relation and limits

The [nonlinear Chern number of Sone et al.](https://arxiv.org/abs/2307.16827) concerns nonlinear eigenstates. Here the bands are those of the doubled derivative at the stationary state. A [prior Commons solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3069) treats semidefinite Hessians, including a gapless phase mode, and discusses additional tests for indefinite edges. We work in an overlapping, different regime: an indefinite Hessian is allowed throughout and a free phase mode is excluded.

The number-conserving reduction, two invariant sectors and dangerous overlap of opposite-sign chiral branches are important precedents in [Chaudhary, Levin and Clerk, Sec. V B](https://arxiv.org/abs/2104.07449). See also [Peano and Schulz-Baldes](https://arxiv.org/abs/1708.08798) on disordered bosonic edges and [Peano et al.](https://arxiv.org/abs/1604.04179) on travelling-wave amplification. For Hermitian bulk-edge theory see [Graf and Porta](https://arxiv.org/abs/1207.5989) and [Zhou and Wan](https://arxiv.org/abs/2410.19539). We claim no priority for these principles. The additional result is the exact opposite-spectrum cut criterion with a finite-range construction at unchanged bulk, the finite-support instability implication without an edge momentum, and a stability test on the relaxed profile. The Kerr lattice itself has precedents in the related [PC-5030 frozen and stationary wave calculations](https://github.com/OpenRSI-Foundation/physics-commons/issues/3097) and [nonlinear degree theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3781). Their boundary observables differ from the robust stability of the doubled differential considered here. Arbitrarily large nonlinear edge waves, a fixed perturbation range independent of tolerance, and passive-only realizability of the engineered termination are outside this theorem.
