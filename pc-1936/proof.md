# A strict contrast improvement for a complete vector Maxwell gap

Denis Titov (Independent researcher), 9 December 2026. Written solution of the three-dimensional existence question in PC-1936, including its specified BCC band pair.

**Three-dimensional result.** Let the material be lossless, nonmagnetic, isotropic and measurable, with permittivity between 1 and K after normalization. For a complete BCC gap above band 136 of fractional width at least 0.003, let B₀ denote the exact empty-lattice lower bound on refractive-index contrast in the problem. Every such medium satisfies

$$
\sqrt K\;\ge\;\sqrt{\frac{B_0^2-2^{-180}}{1-2^{-180}}}\;>\;B_0 .
$$

The gain certified by this displayed constant is extremely small. It establishes strict improvement independent of the layout. It gives neither the optimal contrast nor a new physical design. The same argument works at a fixed lattice and positive band indices whenever the empty-lattice requirement exceeds contrast one, with constants from the two finite sets of modes specified below.

**Two-dimensional application.** On a square lattice, a common TE/TM gap above the first band in both polarizations, of fractional width δ, requires K≥(20R²−1)/9, where R=(2+δ)/(2−δ). In particular, opening a positive gap requires refractive-index contrast greater than √19/3≈1.45297. The direct empty-lattice comparison gives √2 at zero width. The 2D result concerns the shared first gap and arbitrary scalar layouts.

## Fourier concentration at two edges

Integrals are normalized to unit cell mass. With two finite plane-wave sets, take normalized vector trigonometric polynomials p and v supported respectively on Nₗ and Nᵤ different frequencies (counts may be upper bounds). Let Dₗ,Dᵤ bound the sums of the coordinate degree spans of the two sets in reciprocal integer coordinates. A common Bloch phase does not affect magnitudes. For any 0≤w≤1 let α and β be the infima of ∫(1−w)|p|² and ∫w|v|², respectively, over normalized fields in the indicated spaces. Then

$$
 N_u\alpha+N_l\beta\ \ge\ (N_lN_u\,4^{D_l+D_u})^{-1}.                 \tag{1}
$$

To see this, choose a largest vector coefficient of p, whose Euclidean norm is at least 1/√Nₗ by Parseval. Scalar projection onto its unit direction retains this coefficient. Write the scalar projection as a polynomial after removing a monomial. In one variable each coefficient of a polynomial of degree d is bounded in modulus by 2ᵈ times its geometric-mean modulus on the unit circle. Factor into linear factors, expand, and use Jensen's identity that the circle average of log|z−a| is log max(1,|a|). Iterating the coefficient inequality over variables gives a factor 2 to the power of the sum of the coordinate degrees. Logs are integrable for a nonzero polynomial on the torus: induction using a nonzero coefficient polynomial gives an integrable lower bound for the successive averages of the log, while its positive part is bounded. The exceptional slices on which a nonzero coefficient polynomial vanishes have measure zero by the same induction. Thus ∫log|p|≥−log(√Nₗ)−Dₗ log 2. Apply this to both fields and take the arithmetic-geometric mean to get the displayed right side as a lower bound on ∫|p|²|v|². Finally |p|²≤Nₗ and |v|²≤Nᵤ by Cauchy–Schwarz. Split the product integral with w and 1−w, then minimize in the two fields independently. This proves (1) including complex polarizations.

## Bounds on the vector Maxwell fibres

Work on the divergence-free magnetic fields. Write C=i(k+G)× on each Fourier component, with the reciprocal metric understood; fixed global frequency units cancel. The form is ∫ ε⁻¹|Ch|². Put w=(ε−1)/(K−1); K=1 is the homogeneous case and has no complete gap. Pointwise ε=1+(K−1)w and ε⁻¹≤1−(1−1/K)w by the chord inequality. These two uses of the same material produce (1).

Take any lower-edge test momentum. Let l>0 be the squared empty frequency at index j there. Frequencies strictly below l span fewer than the corresponding min–max index. Every trial subspace of that index contains some nonzero h orthogonal to those frequencies. Its remaining Fourier frequencies have |k+G|²≥l. Write P for the transverse projection on the finite shell l≤|k+G|²≤2l. Use its Fourier support as the first set in (1). For every transverse h with this high-frequency support,

$$
 \|\sqrt\epsilon C^{-1}h\|^2
 \le \frac{K-(K-1)\alpha/2}{l}\,\|h\|^2.                          \tag{2}
$$

Indeed on this support the inverse squared curl has multiplier |k+G|⁻². It is bounded above by (I+P)/(2l); extend by zero on all excluded frequencies and longitudinal components. By adjunction and this inequality, the norm squared of multiplication by √ε after the restricted inverse curl is bounded by (K+‖√ε P √ε‖)/(2l). The compressed term equals the supremum of ∫ε|p|² over unit p in the shell, hence is at most K−(K−1)α. The zero mode is excluded since l>0. Cauchy–Schwarz applied to ⟨Ch,C⁻¹h⟩=‖h‖² with reciprocal weights proves that the j-th squared frequency is at least l/[K−(K−1)α/2]. This proof applies directly on finite Fourier trial spaces, using Bessel's inequality for the bounded projection; completion to the usual form domain gives the same estimate.

At an upper-edge test momentum let u>0 be the empty squared frequency at index j+1. Use the span of the first j+1 free transverse modes (including any required static modes). C maps these trial fields into the second finite Fourier set |k+G|²≤u. From the chord bound and the definition of β,

$$
 \lambda_{j+1}(\epsilon,k)\le u[1-(1-1/K)\beta] .                   \tag{3}
$$

The estimate is also true when a trial curl is zero. At momentum zero use the three static fields and the shifted min–max index, which counts two zero branches in the ordered physical bands, precisely as on the task.

For a complete frequency gap of ratio at least R, combine (2) and (3). Put η=1/[(2Nᵤ+Nₗ)NₗNᵤ4^(Dₗ+Dᵤ)]. Equation (1) implies max(α/2,β)≥η. Both factors in the following product lie between zero and their homogeneous extrema, giving

$$
 R^2\frac l u\le [K-(K-1)\alpha/2][1-(1-1/K)\beta]
                   \le K-(K-1)\eta.                                 \tag{4}
$$

Take l at the maximum of the j-th empty band and u at the minimum of the next. Equivalently use uniformly bounded supports and pass to their supremum and infimum. The order statistics of the finitely many relevant free modes are continuous, with the above convention at zero. Thus B₀=R√(l/u) can be used in (4). The homogeneous spectrum has no complete gap: any real wavevector folds into the Brillouin cell. Consequently l≥u and B₀≥R>1 for δ>0. Solving (4) gives the claimed strict improvement.

## Explicit constants in the BCC benchmark

In primitive reciprocal coordinates k∈[−1/2,1/2]³ and n∈ℤ³ the conventional wavevector is T(k+n), where T(x,y,z)=(y+z,x+z,x+y). The singular values of T are 2,1,1. The vectors Tn are exactly the integer triples with even sum. There are 79 such triples of squared length ≤10: the counts at squared lengths 0,2,4,6,8,10 are 1,12,6,24,12,24. Since ‖Tk‖≤√3 and √10+√3<5, these already supply at least 158 physical modes counting two polarizations per frequency. The two empty squared frequencies of interest are therefore below 25 at every k and are positive (two distinct reciprocal vectors differ by length at least √2). Upper-edge support obeys |nᵢ|≤5 since ‖k+n‖≤‖T(k+n)‖<5. For the lower shell the corresponding radius is below √50, hence |nᵢ|≤7. We can take

    Nₗ=15³,  Dₗ=42,   Nᵤ=11³,  Dᵤ=30.

For a scalar-independent additive version, the displayed index bound also exceeds B₀+2⁻¹⁹⁰: write it as B₀√(1+x), where x=2⁻¹⁸⁰(1−B₀⁻²)/(1−2⁻¹⁸⁰). Since 0<x<1, √(1+x)>1+x/3, and B₀−1/B₀≥2003/1997−1997/2003>3/1024.

The denominator defining η is less than 2¹⁸⁰ by integer arithmetic, hence (4) holds with 2⁻¹⁸⁰. In particular this proves a bound above the exact variational B₀ independently of the accuracy of any numerical Brillouin-zone scan. In the motivating paper the value 1.112 is a rounded permittivity-contrast comparison; it is not the exact refractive-index bound. The argument makes no claim to improve its printed decimal places. [Itin, §S7](https://arxiv.org/html/2611.32789v1)

## A larger bound for the first common gap on the square lattice

Use squared-frequency units (π/a)² and let f=∫w. At the corner M the TM scalar problem is the weighted Laplacian, with Rayleigh quotient ∫|∇h|²/∫ε|h|². The free bottom has multiplicity four at l=2, followed by the next squared frequency 10. Write P for its four-mode projection. Inverting the free Laplacian H₀ at M gives H₀⁻¹≤I/10+(1/2−1/10)P. The reciprocal of the TM bottom is ‖√ε H₀⁻¹ √ε‖ and is at most

$$
 \frac12 [K-(K-1)(4/5)(1-c(f))],\quad
 c(f)=\min\{1,f+\sqrt{5f(1-f)/4}\}.                                \tag{5}
$$

Here ∫w|p|²≤c(f) for each normalized corner polynomial. Its L⁴ moment is at most 9/4: for one coordinate the two Fourier terms satisfy ∫|A+Be^(ix)|⁴ ≤(3/2)(|A|²+|B|²)². Apply this first at fixed second coordinate, then integrate the square of the two-coefficient vector norm. For vectors A,B the same bound follows by expanding and using |⟨A,B⟩|≤‖A‖‖B‖. This proves the product bound. By centering w and |p|² and using Cauchy–Schwarz, the integral is at most f+√[f(1−f)(9/4−1)], which proves (5).

For the second TE band at either face centre X or Y, use the span of the two opposite fundamental waves as a trial subspace for −div(ε⁻¹∇). Each normalized trial gradient has unit squared mean in the chosen units. The weighted squared mean with w is at least f−|ŵ(eᵢ)|; its intensity consists of a constant and a first harmonic of amplitude at most one. Parseval and 0≤w≤1 give 2(|ŵ(e₁)|²+|ŵ(e₂)|²)≤f(1−f). At one of the two faces the second squared frequency is therefore at most

$$
 1-(1-1/K)[f-\tfrac12\sqrt{f(1-f)}] .                               \tag{6}
$$

For f≤17/50 the bracket improvement (4/5)(1−c(f)) in (5) exceeds 1/10: the increasing upper estimate for c can be evaluated at 17/50. For f≥17/50, f−√[f(1−f)]/2>1/10. Squaring the equivalent positive-sided inequality reduces to (f−1/10)²−f(1−f)/4>0, whose derivative is positive on the interval and whose value is positive at the left endpoint. In the first range use the simple upper TE bound 1, in the second range the simple TM lower bound 2/K. They imply 2R²≤K−(K−1)/10 and the stated result. This uses opposite polarizations of the same measurable layout. Other band pairings require their own edge analysis.

## Relation to previous work and verification

[Rechtsman and Torquato](https://doi.org/10.1103/PhysRevB.80.155126) developed variational band-gap bounds for optimized two-component layouts and illustrated low-contrast accuracy. [Itin](https://arxiv.org/html/2611.32789v1) gives the exact empty-lattice comparison and numerical designs for the BCC 136 setting. [Our earlier PC-1938 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/350) treated specific simple-cubic bands 2/3 by a corner concentration argument. [The earlier PC-380 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/142) concerns material in spatial windows and disordered networks. The new step here is the lower bound (1) on the overlap of two finite Fourier spaces for the same material. It works for higher vector bands with degeneracies, including BCC 136/137. The proof of the coefficient estimate was included above; see also [Bertin's Mahler-measure notes](https://www-fourier.univ-grenoble-alpes.fr/sites/default/files/files/lecturenotes3_bertin.pdf).

[verify.py](verify.py) checks the FCC counts, the dyadic and rational constants and the benchmark-width ratio. The written Fourier and variational argument is essential. A Lean file checks the real-algebra implication after the analytic bounds; the full Maxwell argument is not machine formalized. [Physics Commons task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1936)
