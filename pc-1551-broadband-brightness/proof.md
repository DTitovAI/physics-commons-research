# Nonuniform source brightness and a sharp broadband coherence frontier

## 1. Specification

[PC-1551](https://openrsi.foundation/openrsi-physics/commons/p/PC-001551/) asks for a reconfigurable system with one specified incoherent source, a prescribed family of modal and polarization targets, and a bandwidth, accuracy and power analysis. We give such a system and a general design theorem. The chosen resource is passive frequency-preserving linear optics with ideal fixed mode interfaces, programmable frequency-independent couplers, phase offsets, true delays and dark dump ports. There is no gain, incident ancillary power, random switching during a measurement, or frequency conversion. The operator is set once for the whole band for each target. These restrictions matter to the optimum. We give a specific source and independent knobs in Section 6.

Let the input cross spectrum in power modes be a positive semidefinite $n\times n$ matrix $S(\theta)$ on a compact band. A diagonal matrix of possibly unequal spectral radiances is sufficient for the example. The theorem also allows arbitrary coherences. For $d$ output modes let $Q(\theta)\succeq0$ have trace one. The desired cross spectrum is $B=P Q$, with spectral power $P\ge0$. For orthonormal transverse vector mode functions $f_a$ (including polarization), a matrix $Y$ specifies the entire kernel
$$
 W_{ij}(r,r';\theta)=\sum_{a,b}f_{a,i}(r;\theta)Y_{ab}(\theta)
                         \overline{f_{b,j}(r';\theta)}.
$$
Use modes in the propagating output space with the declared power inner product. Compatible target matrices give positive kernels on that space. Spatial mode occupations, polarization analyzers and their joint statistics are read from the same matrix. A transfer $T$ produces $Y=TST^*$ with $\|T\|\le1$. Norm without subscript means operator norm. Trace distance is $\|R-Q\|_1/2$ on trace-one matrices. This is the largest absolute error in a normalized power reading $0\preceq H\preceq I$, by separating the positive and negative parts of $R-Q$. At zero power only absolute covariance error has meaning.

At each frequency order the eigenvalues of $S$ and $Q$ separately, decreasingly. Write $s_i$ for the input list through index $d$, truncating or padding with zeros, and $q_i$ for the target list. Set $C=\sum_{i=1}^d s_i$. Define
$$
 D(P)=\sum_{i=1}^d (P q_i-s_i)_+.
$$

**Answer.** At power $0<P\le C$ the best normalized error is $D(P)/P$. Equivalently for allowed error $0\le\epsilon<1$ the largest power (zero denotes no positive feasible power) is
$$
 P_*(\epsilon)=\min\left(C,\ \min_{\substack{A\subseteq\{1,\dots,d\}\\q(A)>\epsilon}}
                   \frac{s(A)}{q(A)-\epsilon}\right)
$$
with sums over $A$ in the ordered lists. For zero error take the minimum of $s_i/q_i$ over $q_i>0$. In particular the full target, including all cross correlations and phases in its eigenvectors, is reachable pointwise exactly when its ordered eigenvalues fit those of the fixed input.

On the band these laws are sharp **in uniform approximation**, in the precise sense of Sections 3–5. No continuously sorted eigenvectors, minimum gap, positive minimum input brightness or fixed rank is needed. Every prescribed continuous feasible power curve can be realized to arbitrary uniform absolute tolerance with the optimal errors simultaneously. For positive power bounded below the normalized errors are uniform as well. We distinguish this claim from exact continuum interpolation by one fixed finite mesh.

## 2. Single-frequency proof

The ordered output powers obey $y_i\le s_i$, the [maximum brightness theorem of Miller](https://arxiv.org/abs/2608.12578). Indeed the nonzero spectra of $Y$ and $S^{1/2}T^*TS^{1/2}$ coincide and the latter matrix is bounded above by $S$. Conversely if a prescribed $Y$ passes these inequalities, map the corresponding input eigenvectors into its output eigenvectors with factors $\sqrt{y_i/s_i}$, setting empty channels to zero. This is a rectangular contraction. Its singular-vector networks and individual attenuators can be built with two-port rotations, phases and unused ports.

For $\operatorname{tr}Y=P$ write $H=B-Y$. The inequalities $B\preceq Y+H_+$ and $Y\preceq Y+H_+$, ordered eigenvalue monotonicity and the trace identity give
$$
 D(P)\le\sum_i(Pq_i-y_i)_+\le\operatorname{tr}H_+
       =\tfrac12\|B-Y\|_1 .
$$
Take the eigenvectors of $Q$ and fill in them with
$$
 r_i=\min\{s_i,Pq_i+\lambda\},\qquad \sum_i r_i=P,\quad\lambda\ge0.
$$
At zero shift the sum is at most $P$, and at a sufficiently large shift it is $C$. The entries stay ordered. Each deficit occurs precisely at an original cap violation, hence equality. The filled vector is unique under this rule even if $\lambda$ is not. Finally $D(P)=\max_A(P q(A)-s(A))$. This proves the inverse formula and avoids a possible erroneous prefix restriction. For instance $s=(6,2,2)$ and $Pq=(4,3,3)$ satisfy every prefix test, yet the least error is $2/10$ at $P=10$. With identical input brightness and $n=d$ one recovers [Qian #3025](https://github.com/OpenRSI-Foundation/physics-commons/issues/3025). For unequal caps the set of normalized output matrices need not be convex.

## 3. Lifting a band of optima through crossings

Rescale frequency by a fixed delay and a phase offset so the closed band is $[-\pi/2,\pi/2]$. Assume $S$ and $B$ continuous, $0\le P=\operatorname{tr}B\le C$. At black frequencies use $D=\sum_i(b_i-s_i)_+$ where $b_i$ are the ordered eigenvalues of $B$ (so $b_i=Pq_i$ where defined). Fix a uniform mesh of $M\ge1$ cells of length $h=\pi/M$. Let $\delta$ be the maximum of the moduli of continuity of $S,B$ on distances at most $h$ in Frobenius norm. Put
$$
 K_j=(1+\sqrt j)(1+\pi j/2),\qquad A_j=\sqrt j\,K_j,\quad
 R=\max_\theta\operatorname{tr}S(\theta).
$$

For either matrix curve $H$ of size $j$, at each mesh node pick *any* ordered orthonormal eigenframe, just once for that node. On a cell connect its frames $U_0,U_1$ by $U(t)=Z^t U_0$ with $Z=U_1U_0^*$ and $t$ the fractional cell coordinate. Choose the eigenangles of $Z$ in an arc of length at most $2\pi(1-1/j)$ by omitting a largest gap, with all absolute angles at most $2\pi$. Repeated eigenvalues use the same angle. This gives a frame of Lipschitz constant at most $2\pi/h$.

If $D_H(\theta)$ is the actual ordered diagonal at any interior point, then
$$
 \|H(\theta)-U(t)D_H(\theta)U(t)^*\|_1\le A_j\delta . \tag{1}
$$
To prove this, write $H_0,H_1$ for the endpoints. Ordered eigenvalues vary by at most $\delta$ individually by the min-max principle. Thus
$\|[Z,H_0]\|_F=\|Z H_0 Z^*-H_0\|_F\le(1+\sqrt j)\delta$.
In the $Z$ eigenbasis, taking the fractional power multiplies the magnitude of each commutator entry by at most $\pi j/2$. Indeed for a nonzero angular gap $x$ in the chosen arc,
$$
 |e^{itx}-1|/|e^{ix}-1|\le |x|/(2|\sin(x/2)|)\le \pi j/2
$$
by the linear lower bound on the sine on each half of $[0,\pi]$. With coincident angles both entries vanish. Add the changes of $H$ and $D_H$ from the left endpoint, then use $\|\cdot\|_1\le\sqrt j\|\cdot\|_F$. This proves (1) even if the exact eigenvectors spin arbitrarily fast.

Write $U,V$ for the resulting input and target frames. At each node take the rectangular diagonal of amplitudes $d_i=\sqrt{r_i/s_i}$ when $s_i>0$, zero otherwise. Interpolate the **amplitudes** linearly, obtaining $D_a$ with missing entries zero. The continuous contraction
$$
 T_h=V D_a U^*
$$
has Lipschitz constant at most $(4\pi+1)/h$. For any two points of one cell,
$$
 \sum_i |r_i-r'_i|\le5d\delta .
$$
Indeed choose their shifts in increasing order. The sum of positive drops from the first vector to the second is bounded by $\sum_i(|s_i-s'_i|+|b_i-b'_i|)\le2d\delta$, by monotonicity in the shift. The absolute difference of the sums is at most $d\delta$. This gives the asserted bound. At an interior point the square of each interpolated amplitude is between its endpoint squares. Multiplying by the current $s_i$ instead of the corresponding endpoint $s_i$ costs at most $\delta$ per entry. Bounding the deviations of the two endpoint fill vectors from the current one gives
$$
 \sum_i|s_i (D_a)_{ii}^2-r_i|\le 11d\delta
$$
where absent entries contribute zero. This estimate does not divide by a small brightness.

Applying (1) first to the source and then to the target yields, with $Y_h=T_hST_h^*$,
$$
 |\operatorname{tr}Y_h-P|\le(A_n+11d)\delta,\qquad
 \|Y_h-B\|_1\le2D(P)+(A_n+11d+A_d)\delta . \tag{2}
$$
The middle comparison is diagonal in the interpolated target frame and has trace norm $2D(P)$ by Section 2. The argument also shows why simply interpolating independently chosen optimal **transfers** could fail. Opposite arbitrary frame phases could make that interpolation vanish between two perfect nodes.

## 4. One causal circuit, with a finite-length estimate

Extend $T_h$ by the straight segment between its endpoints across the unused semicircle. It stays contractive, with circular Lipschitz constant $L=(4\pi+1)/h$ as an upper bound. Use [Qian's complementary-delay layout](https://github.com/OpenRSI-Foundation/physics-commons/issues/3025) with a modified splitter. For $N\ge1$ active paths let $J=N+1$, $\theta_j=2\pi j/J$ for $0\le j<J$, and take
$$
 a_l=\sqrt{2/(N+1)}\sin\!\left(\frac{\pi(l+1)}{N+1}\right),
 \quad 0\le l<N,\qquad a_N=0.
$$
The last path is a guard. The real splitter column has unit norm by summing the sine squares. Apply the delays and offsets $e^{il\theta}$ using the positive delay convention. After a $J$-port unitary Fourier transform the amplitude in bin $j$ is
$$
 b_j=J^{-1/2}\sum_{l=0}^{N-1}a_l e^{il(\theta-\theta_j)} .
$$
Use the same split on every input channel. In bin $j$ program the constant contraction $T_h(\theta_j)$, then apply the inverse Fourier transform on the paths of each output channel. Discard the guard output. The active paths receive the complementary phases $e^{i(N-1-l)\theta}$ and the conjugate splitter collects their projection onto $a$. All physical delays are nonnegative. Multiplying these matrices gives the selected transfer, apart from the common phase $e^{i(N-1)\theta}$,
$$
 T_N=\sum_j w_j T_h(\theta_j),\qquad w_j=|b_j|^2,\qquad \sum_jw_j=1.
$$
The weights multiply **amplitudes**. The optical fields in the paths from a single input mode are mutually coherent at a fixed frequency.

The guard makes the following first moment exact at every frequency:
$$
 \sum_j w_j \cos(\theta-\theta_j)
 =\sum_{l=0}^{N-2}a_la_{l+1}
 =\cos(\pi/(N+1)).
$$
In the expansion with the extra factor $e^{i(\theta-\theta_j)}$ the integer $l-k+1$ lies between $2-N$ and $N$, so only zero survives the Fourier sum. The last equality follows by adding the two neighbors of each sine, with zero boundary values. For circular distance $\rho_j$, the inequality $\rho_j\le\pi\sin(\rho_j/2)$ and Cauchy–Schwarz imply
$$
 \sum_jw_j\rho_j\le\pi\sin\frac{\pi}{2(N+1)}
 \le\frac{\pi^2}{2(N+1)},\qquad
 \|T_N-T_h\|\le v=\frac{L\pi^2}{2(N+1)}.
$$
Dropping the common phase does not affect $Y_N=T_N S T_N^*$. Expanding the covariance difference in its two factors gives $\|Y_N-Y_h\|_1\le 2Rv$ by contractivity. Thus, with
$$
 E=(A_n+11d+A_d)\delta+2Rv,\qquad p_N=\operatorname{tr}Y_N ,
$$
we have uniformly
$$
 |p_N-P|\le E,\qquad \|Y_N-PQ\|_1\le 2D(P)+E.
$$
For $P>E$,
$$
 \frac12\|Y_N/p_N-Q\|_1\le D(P)/P+E/P. \tag{3}
$$
Indeed replacing the denominator $p_N$ by $P$ costs $|p_N-P|/P$ in trace norm before the factor $1/2$. Take $M=\lceil\sqrt N\rceil$. Then $E\to0$ for continuous curves, and $E=O(N^{-1/2})$ for Lipschitz curves in fixed dimensions. This is an upper bound on a construction, with no claim of optimal complexity. A common modulus of continuity and brightness bound give one size for the entire family. Only the bin settings need to change. Without common regularity the size can depend on the target.

## 5. What is sharp over the band

* A continuous desired covariance belongs to the uniform trace-norm closure of outputs exactly when its eigenvalues are pointwise below the respective input caps. Necessity passes to the limit. Sufficiency follows from $D=0$. Even scalar exact matching by a finite delay circuit can fail. With constant nonzero input and a continuous target zero on an interval but positive elsewhere, a finite sum of delayed amplitudes would vanish on the interval and hence identically.
* For a continuous prescribed shape $Q$, the largest constant spectral power in the closure with normalized error at most $\epsilon$ is $\inf_\theta P_*(\theta,\epsilon)$, interpreting zero as no positive uniform power. Here and for varying feasible schedules the sense of attainment is uniform convergence of powers and vanishing excess over the allowed error. Necessity follows from the single-frequency inequality at the actual power. More generally the best uniform error for a positive continuous schedule is $\max_\theta D(P(\theta))/P(\theta)$.
* For varying power the optimal band integral, allowing vanishing uniform **absolute** tolerance, is $\int P_*(\theta,\epsilon)\,d\omega$, in the source's spectral measure convention. This statement also handles discontinuous optimal powers. To see it, for $\eta>0$ let $p_\eta$ be the largest $0\le p\le C$ with $D(p)-\epsilon p\le\eta$. It is continuous. Upper semicontinuity follows by compactness, and every positive value can be approached from below by strictly feasible smaller values by convexity and strict feasibility at zero. At zero the lower bound is automatic. As $\eta\downarrow0$, $p_\eta\downarrow P_*$. Design for $B=p_\eta Q$. Then
$$
 \tfrac12\|Y_N-p_N Q\|_1\le\epsilon p_N+\eta+(1+\epsilon)E .
$$
Choose the mesh separately for each $\eta$ so $E\to0$. Bounded convergence proves achievability. Conversely, a circuit obeying this error criterion with absolute slack $\xi>0$ has $p_N\le p_\xi$ everywhere by Section 2. When $\inf P_*>0$ the same limit is attainable with vanishing uniform normalized slack as well. No normalized assertion is needed at black frequencies.

The closure criterion for a prescribed covariance also extends to trace-norm continuous positive trace-class curves on fixed separable spaces with increasing finite mode interfaces. Compress both input and desired output to increasing finite sections. The trace-norm errors go to zero uniformly by finite-rank approximation, contractivity of compression and compactness of the two images. If the full lists fit, the eigenvalues of the compressed target still fit the full input list by min-max. Clipping them to the compressed input list costs at most the discarded input trace in sum, again by min-max and padding by zeros. To avoid choosing frames at a crossing, apply the finite circuit theorem directly to the compressed target **after** reducing its total trace to the smaller of that trace and the sum of the available caps, by proportional scaling (zero at zero). This continuous reduction costs at most the same discarded trace and the remaining $D$ is bounded by it. Thus no choice of continuous eigenvectors for clipping is required. Necessity follows by compact-operator min-max. This extension allows the number of channels to grow.

## 6. Four independent incoherent inputs

For example take an optical band from 190 to 200 THz, $\theta=(\omega-2\pi\,195\,\mathrm{THz})\Delta$ with $\Delta=50$ fs. Use four mutually incoherent input ports with fixed spectral powers, in common units per unit angular frequency,
$$
 S=\operatorname{diag}(6+\tfrac12\sin\theta,\ 3,\ 2,\ 1-\tfrac12\sin\theta).
$$
The total is 12. At the output choose two paraxial azimuthal modes of charges $+1,-1$ with a common radial intensity envelope, each with horizontal and vertical polarization in the modal description. A target family is
$$
 Q=u\,|+\rangle\langle+|\otimes R_+
       +(1-u)\,|-\rangle\langle-|\otimes R_- ,
$$
where $0\le u\le1$ and $R_\pm$ independently range over positive two-by-two matrices of trace one. Take constant controls or continuously varying controls with a common Lipschitz bound. The orbital populations are $u,1-u$, while the conditional Stokes vectors (on occupied modes) are arbitrary and independent. Equal $R_\pm$ set the net polarization independently of the orbital spectrum. Different $R_\pm$ control their correlation. Coherent off-diagonal blocks can also be prescribed subject to positivity by using the general theorem.

For **every** such setting, even for arbitrary trace-one four-mode targets, power $2$ is possible with arbitrarily small absolute error, since $q_i\le1/i$ and $\min_i i s_i\ge2$. This is the best uniform guarantee. The flat target $I/4$ is limited to $4s_4$, dipping to 2 at the upper edge. For a pure target it is $s_1$, with worst frequency $5.5$. Thus ideal uniform exact-shape efficiencies in the closure are respectively $1/6$ and $11/24$ of the same source. These are powers for the selected output ports. Rejected power leaves by other ports. In contrast, for an input with missing modes, the formula for $D$ can impose a positive error even at arbitrarily low transmitted power.

A finite size guarantee is particularly simple for settings constant over the band. Choose any fixed eigenframe $V$ of $Q$ and program the bins for the continuous contraction
$$
 A(\theta)=V\,\operatorname{diag}(\sqrt{2q_i/s_i(\theta)}).
$$
Its operator Lipschitz constant is at most $1/2$ since each entry before multiplication by $V$ is at most one and its derivative is bounded in magnitude by $|s'_i|/(2s_i)\le1/2$. The straight extension across the unused semicircle keeps this bound. Section 4 applied directly to $A$, without the frame mesh, gives
$$
 |p_N-2|\le \frac{6\pi^2}{N+1},\qquad
 \frac12\|Y_N/p_N-Q\|_1\le\frac{3\pi^2}{N+1}
$$
when the power bound guarantees positive output. With $N=8192$ active taps this guarantees spectral power above $1.9927$ and normalized error below $0.00362$ simultaneously for all frequencies, with the same hardware size for every constant setting. This is a sufficient size under ideal conditions.

## 7. Scope, sources and verification

The [structured waves roadmap](https://doi.org/10.1088/2040-8986/acea92) motivates the question. Related progress includes [polarization control of thermal emission](https://arxiv.org/abs/2301.12301), the [leaky-mode multiplexing work](https://doi.org/10.1002/lpor.72007) (metadata and abstract), and [structured coherence synthesis](https://arxiv.org/abs/2606.07991). See also [Roques-Carmes, Fan and Miller](https://doi.org/10.1038/s41377-024-01622-y) for partially coherent mode processing, [Hashemi et al.](https://arxiv.org/abs/2601.09802) for programmable two-mode control and [Clements et al.](https://arxiv.org/abs/1603.08788) for unitary meshes.

Input brightness majorants, mode decompositions and interferometers are prior art. [Qingyun Qian's equal-radiance solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/3025) already has a sharp white-source error law and a complementary-delay approximation including rank changes. The additional results here are the unequal-cap accuracy and power laws, a continuous near-optimal synthesis through crossings of **both** spectra without dividing estimates by small eigenvalues, and a uniform tapered-delay estimate. General gain, diffuse illumination of unused ports, dispersion errors in the assumed interfaces and laboratory demonstrations lie outside the model. The accompanying numerical checks test formulas and failure modes. The continuum assertions depend on the proofs above.
