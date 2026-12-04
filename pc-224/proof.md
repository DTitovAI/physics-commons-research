# An explicit two-dimensional set of admissible D-wave scattering lengths

We use the single-center crossing-symmetric conformal expansion of Guerrieri, Penedones and Vieira with the pion mass set to one. Within the stated finite-energy and low-partial-wave restrictions, we obtain a degree-four family with independently variable isotensor and isoscalar D-wave threshold coefficients. The physical dispersive target is imposed in constructing the center. This construction proves compatibility and non-identifiability from the chosen constraints; it does not constitute a measurement or a refit to experimental phase shifts. [Original conformal bootstrap](https://arxiv.org/abs/1810.12849) · [Guerrieri, Häring and Su, Tables 1–2 and Appendix A](https://arxiv.org/html/2410.23333v2)

## A finite rectangle with continuous-energy certificates

The following entire closed rectangle of D-wave threshold coefficients is attainable in the real convex hull of four rational amplitudes.

$$ .00145\le a_2^{(0)}\le .00205,\qquad .00011\le a_2^{(2)}\le .00023.$$

The amplitudes simultaneously have sign-changing scalar Adler zeros in the specified windows, the physical S-wave scale window and the S- and D-wave threshold positivity inequalities. On the entire interval $16\le s/m_\pi^2\le100$, the five allowed partial waves through spin two are inside their respective unitarity disks, and the three isospin absorptive tails at $t=m_\pi^2$ are nonnegative. In addition, $a_0^{(0)},a_0^{(2)},a_1^{(1)}$ are within $10^{-6}$ of $.217,-.0444,.0379$ respectively. The two latter values are independent literature inputs from Table 2 and exceed the benchmark's constraints in specificity. The family has rational coefficients at rational points of the rectangle; for arbitrary real points use real coefficients.

Four explicit rational vertices were checked. The D-wave outputs are linear functions of the coefficients. At fixed real energy the unitarity condition is membership in a closed disk in the complex partial-wave plane, hence convex. The low-energy values, endpoint signs, positivity inequalities and tails are linear or affine in the amplitude. Bilinear interpolation on the rectangle is a convex combination of the four vertices and gives the prescribed pair of D-wave observables exactly. The extra S- and P-wave error tolerances are preserved by the same convexity.

The proof is finite. Each vertex has an exact D-wave identity over $\mathbb Q(\sqrt6)$. The program calls the original existing interval-physics routines with the exact rational coefficients, verifies the full energy domain including intermediate energies, and independently evaluates the supplementary S- and P-wave thresholds with real-ball arithmetic. The official submission is the rounded decimal center with 19 terms. It passes the unmodified checker's normal input path with the upper discrepancy **$3.324355190635703\times10^{-14}$**, compared with the baseline 1. The registered result refers only to the specified threshold metric. The published fit incorporates phase shifts, resonance and lattice information which the present construction does not fit. [Five rational certificates](family) · [Supplementary interval results](family-verdict.json) · [Registered decimal result](check_output.txt)

## Construction and exact reconstruction

Let $r(z)=(d-\sqrt{4-z})/(d+\sqrt{4-z})$, $d=2\sqrt6/3$. The coefficients of $r(w)$ through quadratic order are
$$v=(d-2)/(d+2),\quad v_1=d/[2(d+2)^2],\quad
 v_2=d/[32(d+2)^2]+d/[8(d+2)^3].$$
In particular $v=-5+2\sqrt6$. Expand each symmetrized basis monomial at $r(s)=1,\ t=w,\ u=-w$. For each isospin, the D length equals $8/15$ times its quadratic coefficient. The S length is its constant coefficient, and the P length is $2/3$ times the odd-channel linear coefficient. These factors follow from $t=-2k^2(1-x), u=-2k^2(1+x)$ and Legendre projection. The $s$ dependence of the conformal monomial does not contribute at the leading nonzero spin: lower angular powers project to zero.

A 41-energy conic program supplies starting coefficients and targets the two conjugate D-wave equations as well as the physical ones. The grid is used only for proposing candidates. With the nonpivot coefficients rounded to eleven decimal places, four independent rational linear equations fix the remaining coefficients. The pivots are the exponent triples $(0,0,1),(0,0,4),(0,1,3),(2,0,2)$. The target pair and its conjugate then agree exactly. Across the five amplitudes the largest absolute pivot correction is below $3.4\times10^{-10}$. The interval reconstruction supplies independent continuum checks. [Conic search](fit.py) · [Exact reconstruction](exact_threshold.py) · [Physical-domain verification](verify_family.py)

## An exact distinction between rational and finite decimal coefficients

For the entire submitted conformal basis up to total degree eight, write $(a_2^{(0)},a_2^{(2)})=(A+B\sqrt6,C+D\sqrt6)$. For each of its 61 unit monomials, $4000A$ and $100000C$ are integers and their difference is divisible by three. This is a finite exact identity: the accompanying 61-column enumeration uses the coefficients of $r$ above, with all field operations over the rationals and $\sqrt6$. A finite decimal coefficient belongs to $\mathbb Z[1/10]$, where reduction modulo three is well-defined since 10 is a unit. Therefore $4000A-100000C$ still vanishes modulo three for any linear combination with finite decimal coefficients. For the prescribed rational pair $(.00175,.000170)$ this difference equals $7-17=-10$, nonzero modulo three. Thus the formal exact target is impossible with finite decimal coefficients in this full basis, even if more significant digits are allowed. It is attained by the displayed rational center. The tiny positive numerical certificate concerns a nearby decimal model. [Exact basis audit](exact_threshold.py)

Denis Titov (DTitovAI), assisted by OpenAI Codex.
