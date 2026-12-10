# Sharp recovery of binary optical designs and the optimal seven-layer reflector

Denis Titov · 10 December 2026

## Results

PC-5024 asks for tightness, performance guarantees or a large gap for the unregularized semidefinite relaxation of specified binary Maxwell design families. We give a sharp answer for lossless single-frequency binary reflecting ports with real coherent readout. If the readout power has real matrix rank r, the greatest universal guarantee on the ratio of feasible optical power to the SDP value is

$$k_r=r\left[\frac{\Gamma(r/2)}{\sqrt{\pi}\,\Gamma((r+1)/2)}\right]^2.$$

The guarantee is 1 for rank one, 8/π² for rank two and 3/4 for rank three. Across all ranks the sharp infimum is 2/π. We give a criterion for a rank-one optimum, a rounding procedure and an explicit optical family approaching equality. The underlying PSD Grothendieck inequality and the sphere constants are classical. The specific claim is their exact realization, sharpness and recovery as powers in a passive binary Maxwell boundary problem. Real readouts, uncoupled design ports, a fixed monochromatic input and independent binary options are hypotheses of this theorem. [Sparse-QCQP Maxwell formulation](https://arxiv.org/abs/2303.17691) · [Briët, de Oliveira Filho and Vallentin](https://arxiv.org/abs/0910.5765)

In the **different**, coupled seven-cell slab of the registered problem we also determine the maximizing physical design for **every** second-material permittivity b in [2,6]. Of the 128 designs only seven can ever maximize reflectance; there are exactly six switches. The optimum is strictly increasing, attaining its global maximum of 0.646882707187… at b=6. This also sharpens our December 4 lower bound on the SDP gap on the same interval [5.1794,5.1795] from 204,273 ppm to 205,261 ppm, using the same previously deposited Gram witness. The latter figure is a new mathematical guarantee derived from the physical envelope. [Previous seven-cell result, #202](https://github.com/OpenRSI-Foundation/physics-commons/issues/202) · [Earlier three-cell result of Bo Chen, #195](https://github.com/OpenRSI-Foundation/physics-commons/issues/195)

A new cover supplies a comparable guarantee over an interval 210 times wider. The previous single interval had width 0.0001. The entire interval [5.163,5.184] has width 0.021 and gap at least 0.204416, certified throughout by the unmodified checker on 2,688 adjoining rational intervals. The written bounds sharpen the uniform floor to 0.204461. One representative subinterval scores 205,182 ppm (L3) in a separate run.

## 1. A passive binary boundary system

Use n independent single-mode lossless ports in the same physical impedance normalization. Write aᵢ for the incident and uᵢ for the reflected wave. The boundary electric and magnetic amplitudes are eᵢ=aᵢ+uᵢ and hᵢ=aᵢ−uᵢ. In each design cell independently choose either reactive termination hᵢ=i sᵢ eᵢ, sᵢ∈{−1,+1}; both are lossless at the operating frequency. These are ordinary impedance boundary data for a TEM port. Equivalently (1+i sᵢ)eᵢ=2aᵢ, an affine diagonal Maxwell system. Then uᵢ=−i sᵢaᵢ. Take equal inputs aᵢ=1/√n, so total incident power is one. A fixed real contraction B sends the reflected amplitudes to the measured modes. Such readout can be realized by a lossless orthogonal mixing with unused ports: dilate its singular values with planar rotations. Its collected power is sᵀCs/n, C=BᵀB, 0≤C≤I. Fixed port isolation and a coherent output measurement are part of this specified design family. A stack with internal multiple scattering is treated separately in Section 5.

The ordinary complex binary QCQP eliminates sᵢ by requiring the product of one local residual and the conjugate of the other to vanish. In the homogenized coordinate yᵢ=i uᵢ/aᵢ and drive v, the two residual factors are nonzero constants times yᵢ−v and yᵢ+v. Thus the constraints are (yᵢ−v)* (yᵢ+v)=0. The rank drop, with drive variance one, enforces unit diagonal on the y-block and real correlations with the drive. Every real PSD matrix X of diagonal one occurs, by adjoining the drive as an independent unit Gram vector. Every feasible complex matrix has real part feasible in the real elliptope and the same objective for real C. Hence the two powers are exactly

$$nP^*=\max_{s_i=\pm1} s^TCs,\qquad nU=\max_{X\succeq0,\,X_{ii}=1}\operatorname{tr}(CX).$$

Positive-semidefinite rank one of the full complex lift implies yᵢ/v is real with magnitude one. Consequently a rank-one optimum exists exactly when there is a sign vector s such that

$$\operatorname{Diag}\big(s_i(Cs)_i\big)-C\succeq0.$$

Indeed this is a feasible dual slack with matching value. Conversely, a matching sign optimum has a dual optimum because the real primal has a strictly feasible identity matrix. Complementarity annihilates s, forcing exactly these diagonal entries.

## 2. Sharp ratio for rank r and a feasible recovery procedure

For C of positive rank r, choose B∈ℝʳˣⁿ, with columns bᵢ. Maximizing the Euclidean norm of a signed sum by a supporting direction gives

$$\sqrt{nP^*}=\max_{\|v\|=1}\sum_i |b_i^Tv|=:M.$$

For unit SDP vectors xᵢ, the square root of the relaxed objective before the input normalization is ∥Σᵢ bᵢ xᵢᵀ∥_F. Taking the Frobenius dual norm, then maximizing each xᵢ independently, gives

$$\sqrt{nU}=\max_{Y\succeq0,\operatorname{tr}Y=1}\sum_i \sqrt{b_i^T Y b_i}.$$

In this identity Y=DDᵀ for a unit-Frobenius r-by-n matrix D, and r≤n. The optimization in Y is a convex optimization problem (maximization of a concave function). Let Y be any maximizer. For u uniform on the real unit sphere of dimension r−1, set aᵣ=E|u₁|. A beta integral gives aᵣ=Γ(r/2)/(√πΓ((r+1)/2)), including a₁=1 with the two-point sphere. Rotational symmetry gives

$$a_r\sqrt{nU}=\mathbb E\sum_i |b_i^T\sqrt Y u|
          \le M\,\mathbb E\|\sqrt Y u\|\le M/\sqrt r.$$

The last step uses E uuᵀ=I/r and Cauchy–Schwarz. Squaring proves the claimed guarantee.

To recover settings from Y, draw u on the sphere with density proportional to w(u)=∥√Y u∥, put v=√Y u/w(u), and choose sᵢ=sign(bᵢᵀv), breaking exact zeros arbitrarily. Rejection sampling accepts a uniform draw with probability w(u)≤1; its mean acceptance is at least aᵣ by concavity in the eigenvalues of Y and the simplex extreme points. The returned norm ∥Bs∥ is at least Σᵢ|bᵢᵀv|. Under the specified density its expectation is at least aᵣ√(rnU), then Jensen gives expected physical power at least kᵣU. For fixed r one can instead evaluate the sign cells cut out by bᵢᵀv=0 on the sphere to recover the physical optimum exactly. A maximizing direction can be perturbed into a full cell without losing its maximizing real sign objective: terms with zero dot product do not enter its supporting value. Zero columns can be assigned either sign.

## 3. Sharpness uses physical projectors

Fix r. Let V have as rows the normalized directions z/∥z∥ for all nonzero integer z in the Euclidean ball of radius m in ℤʳ, retaining repetitions of a direction. Sign changes and coordinate permutations give VᵀV=(n/r)I exactly. Select the readout projector C=(r/n)VVᵀ; its orthonormal row factor is a passive detection of r real linear combinations. The relaxed witness X=VVᵀ achieves U=1, which is optimal since C≤I. The physical fraction is

$$P^*=r\left(\max_{\|v\|=1}\frac{1}{n}\sum_i |V_{i,:}v|\right)^2.$$

Lattice Riemann sums on the solid ball give the spherical mean aᵣ in each fixed direction as m grows. The singularity at the origin has measure zero. The functions of v being averaged are 1-Lipschitz, so compactness and a finite net give uniform convergence. Hence P*→r aᵣ² at each r. Across ranks, a standard normal vector G has independent direction and radius, so √(2/π)=E|G₁|=aᵣ E∥G∥≤aᵣ√r. Stirling's formula gives kᵣ→2/π. This yields the sharp dimension-independent bound and, since U≤1, the sharp supremum 1−2/π of the incident-power additive gap.

For a finite planar example use the n undirected axes at angles πj/n. The best signs place the n directions on one semicircle (maximize their projection onto the signed sum). Away from ties, these are n consecutive vertices of a regular 2n-gon; ties are covered by continuity of the supporting function. Their sum has magnitude 1/sin(π/(2n)). The projector above therefore gives U=1 and P*=2/[n²sin²(π/(2n))] for n≥2. At n=4 the true maximum is (2+√2)/4≈0.853553. With many planar ports the maximum tends to 8/π². The finite verifier also enumerates three-port and six-port controls. [Exact calculations](verify.py)

## 4. Exact equations of the registered seven-cell slab

The model and bit convention here are those of our earlier PC-5024 seven-cell submission. Number cells j=0,…,6 from the incident side. Mask m sets the real part εⱼ to b if bit j of m is 1, and to 1 otherwise. The imaginary part is fixed at +1/20. Multiply the finite-difference Maxwell matrix by 325. Its off-diagonal entries are −325. Its diagonal entries are wⱼ=650−20 εⱼ−i, with 315+80i subtracted at each of the two boundary cells. The right-hand side is (−160i,0,…,0). The imaginary part is diagonal and strictly negative definite, so every matrix is invertible for every real b.

Set d₇=1,d₈=0 and dⱼ=wⱼ dⱼ₊₁−325²dⱼ₊₂ for j descending. The reflected field equals −160i d₁/d₀−1. Its exact power is the ratio Aₘ/Dₘ of real integer polynomials, where Aₘ=|−160i d₁−d₀|² and Dₘ=|d₀|²>0. The certifier generates these polynomials separately for all 128 masks.

## 5. Optimal designs at every material value

As b increases from 2 to 6, the unique maximizing masks, in order, are 120, 60, 56, 28, 14, 7 and 99. At each switch precisely the adjacent pair ties. The six switches, rounded for display only, are 2.84980453162, 3.20764256256, 3.52757816419, 4.18270008431, 4.29280174803 and 5.17945487042. Each exact switch is the sole root in its supplied rational bracket of AₘDₙ−AₙDₘ for its adjacent pair. The machine-readable brackets have width less than 10⁻¹². It is therefore possible to specify an exact maximizing design even for an algebraic material value at a switch. [Polynomials and rational intervals](slab-verification.json)

For clarity, the exhaustive proof uses no sampling assumption. For each shelf outside the six root brackets the certifier proves a strictly positive difference numerator between its winner and each of the 127 competitors. In each root bracket both adjacent contenders strictly dominate the 126 others. For the adjacent pair the difference numerator decreases strictly across the bracket with opposite signs at its two ends. Finally A′ₘDₘ−AₘD′ₘ is strictly positive wherever that mask is a winner. This proves continuity and strict increase of the envelope on the entire interval, and the exact global maximum at b=6, mask 99, is

$$P^*(6)=72601727046504966677278081851218401/112233216686553407434993871976709921.$$

The proof of positivity is an exact coefficient test. To test a degree-d integer polynomial p on [L/D,R/D], form Dᵈ(1+y)ᵈ p((L+Ry)/(D(1+y))). Strictly positive integer coefficients, including the leading and constant ones, imply strict positivity throughout the closed interval (take the leading term for the right endpoint). Exact bisection is available if needed. The seven shelves and six transition neighborhoods give 2,401 strict competitor comparisons. Independently, direct Gaussian-rational solves of the seven simultaneous equations, 128 masks at each of seven permittivities, recover all seven predicted winners. [Certificate generator](slab.py) · [Direct field solves](verify.py)

## 6. Reusing the previous witness

On [5.1794,5.1795] the seven-cell Gram witness deposited in #202 gives a lower bound of 0.669765908320… on the relaxed power. Its value is the smaller endpoint quotient of two affine quantities with positive denominator. The positive-semidefinite pencil interpolates between positive integer-weighted sums of outer products. The binary constraints are quadratic or lower in the interpolation parameter and vanish exactly at both ends and the midpoint, for all seven rows. The verifier checks these facts directly from the unchanged, attributed file. By the newly proved monotonicity the true physical power on this interval is bounded above by the reflectance of mask 99 at its right end, 0.464504825902… . Their difference is 0.205261082417… . Thus U−P*≥0.205261 on the entire interval. The old registered program credited 0.204273 using its own prescribed bound on physical power. The strengthened value uses the exact envelope and is for mathematical review. It is a lower bound on the relaxation gap; an exact optimum of the slab SDP is not asserted. [Independent verification of the pencil and gap](gap.py) · [Original witness in #202](https://github.com/DTitovAI/physics-commons-research/blob/c26cbc68c7cfd9bd281bc4fba71cea5e7eaf2d6d/pc-5024/submission/certificate.json)


## 7. A 210-fold wider certified interval at a higher floor

Divide [5.163,5.184] into 42 equal pieces of width 1/2000. Each uses a rational seven-by-seven polarization factor. For a fixed invertible factor P and homogeneous drive v, write G for the background Green matrix times 4/65 and e for its incident solution. Set E=GP+ev. The seven equations (PP†)ⱼⱼ−(b−1)(PE†)ⱼⱼ=0 are linear in the drive column v†. Invert P to satisfy them exactly at each chosen b. A positive Gram matrix is obtained from the columns of (E;v), scaled by b−1. Upon interpolation between two endpoints, the polarization block is proportional to b−1 and the polarization–drive block is affine in b−1. This preserves the binary constraints along the segment, as in the previous #202 construction. Here every segment is also checked independently by evaluating the quadratic equality polynomials at three distinct points. For a feasible interpolant the reflected power after drive normalization is at least the smaller endpoint quotient. Subtract the true physical maximum at the right endpoint, using monotonicity from Section 5. The smallest exact floor rounded down among the 42 intervals is 204,461 ppm. [Rational factors](wide-seeds.json) · [Mathematical cover and results](wide-verification.json) · [Verifier](wide.py)

For the official program subdivide each of the 42 pieces into 64 equal parts and regenerate its rational-endpoint pencil on each part. The raw inputs are deterministically reconstructible from the supplied factors. Each subinterval is 1/128000 wide. All 2,688 intervals pass the unmodified local project checker at L3 with a minimum of 204,416 ppm. The program supplies its own upper bound on physical power. The strongest single registered certificate in this cover scores 205,182 ppm and is included for intake. These figures distinguish one certificate, the minimum across all official runs, and the sharper mathematical floor across the whole interval. The prior checker's 204,273 ppm applied on [5.1794,5.1795]; its separate much lower guarantee already covered [2,6]. [Representative input](submission/certificate.json) · [Official local verdict](check_output.txt) · [Rebuild all inputs and rerun](registered.py) · [Scores and hashes](registered-verification.json)
