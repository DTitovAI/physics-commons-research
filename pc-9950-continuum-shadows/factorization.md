# Which properties of perturbative DVCS enter the argument?

## 1. Channel and scale dependence

Use the usual massless, leading-twist vector coefficient in a standard collinear scheme such as $\overline{\rm MS}$ at spacelike $Q^2$, fixed momentum transfer and fixed active flavors. Select a charge-even flavor nonsinglet with nonzero electromagnetic projection, for instance opposite deformations of $u$ and $d$ and zero for the other flavors. Since their squared charges differ this does not decouple by a flavor cancellation. The singlet deformation is zero. Flavor symmetry preserves the nonsinglet sector, so that no gluon deformation is required.

The physics inputs are standard factorization and the hard-kernel dispersion property. For factorization see [Collins and Freund, §II](https://arxiv.org/abs/hep-ph/9801262). For the coefficient convention see [Braun, Ji and Schoenleber, §II around (4)–(5)](https://arxiv.org/abs/2207.06818). Suppress the fixed charge and normalization. The quark coefficient is $C(x/\xi,Q^2/\mu^2,a_s(\mu))/\xi$ with $a_s$ the perturbative coupling. One can integrate against the odd part of the quark distribution on the whole interval and absorb the corresponding overall constant. At the input scale and through any fixed power $n$ the required coefficient list is **finite**. At each order the hard dependence on the one scale ratio is polynomial in $\log(Q^2/\mu_0^2)$ in this massless scheme. For example the finite part of a term $\exp(j\varepsilon\log(Q^2/\mu_0^2))$ times a Laurent series with a finite pole takes only finitely many logarithms. Renormalization and collinear counterterms at a fixed order preserve this property. Equivalently it follows by solving the scale equation order by order from the hard scale. Include every coefficient of every logarithm, including the constant term.

To verify the role of evolution, write $s=\log\mu^2$ and let $U(s,s_0)$ evolve an input column. Denote the full coefficient row by $C_s$ here, including the convolution measure. The evolution and coefficient equations in the same scheme are
$$
 \frac{dU}{ds}=P_s U,\qquad U(s_0,s_0)=1,\qquad
 \frac{dC_s}{ds}=-C_s P_s .
$$
The derivative includes the running coupling. These opposite actions follow from the same operator renormalization, since the coefficient transforms by the inverse change of the operator basis. In particular no commutation of evolution kernels is required. Re-expand all factors in $a_s(\mu_0)$ and work modulo $a_s(\mu_0)^{n+1}$. The product rule gives
$$
 C_s U(s,s_0)=C_{s_0}\quad\text{in this truncated ring}.
$$
Thus annihilating each input-scale row at every skewness suffices. A separate renormalization scale can be re-expanded in the same coupling. This is coefficientwise cancellation on a fixed-order scale interval. It is neither a uniform estimate as $\xi\to0$ on unknown higher orders nor a claim for a numerical evolution that iterates a truncated generator without truncating its exponential.

## 2. Why compact distributions occur

The hard-scattering dispersion relation is the physical input here, **for the partonic kernel**, independently of any small-$x$ behavior of a hadron. See [Diehl and Ivanov, §3.1, especially (22) and (26)](https://arxiv.org/abs/0707.0351) and [their all-order discussion around (8)–(10)](https://arxiv.org/abs/0712.3533). In the variable $z=x/\xi$ the two cuts are at $z\ge1$ and $z\le-1$, including possible endpoint poles. The kernel is real between the cuts. The two physical boundary prescriptions are opposite as functions of $z$. The argument uses only dispersion with finitely many subtractions and a tempered discontinuity. It does not need the stronger unsubtracted form displayed in those references, a particular Regge exponent, or pointwise integrability at threshold. This is an application of the standard fixed-order spacelike hard-kernel dispersion framework, not a new proof of QCD factorization or dispersion. If initially given for arbitrary fixed values of the scale log at one perturbative order, the same property for each log coefficient follows by finite polynomial interpolation.

For clarity, here is the reduction in the presence of subtractions. Combine the two signed cut densities (with normalization and crossing sign) into a real distribution $R$ on $|\omega|\ge1$. The analytic dispersion formula with sufficiently many subtractions at zero is
$$
 C(z)=P_{L-1}(z)+z^L
 \left\langle R(\omega),\frac{\omega^{-L-1}}{1-z/\omega}\right\rangle ,
$$
where $P_{L-1}$ has degree at most $L-1$. Subtracting more Taylor terms changes just the polynomial. Choose $L$ large enough for convergence in a finite set of Schwartz seminorms controlling the tempered pairing. This can be done because derivatives of the weight have arbitrarily high power decay as $L$ increases. Use a cutoff equal to one on the support and vanishing near $\omega=0$. The pairing at infinity means a limit of smooth large-radius cutoffs. Define
$$
 \langle T,\phi\rangle=\langle R(\omega),\omega^{-L-1}\phi(1/\omega)\rangle .
$$
This is a compact distribution on $[-1,1]$, as the same estimates bound the pairing by finitely many derivatives of $\phi$ on a fixed compact interval. It covers threshold delta functions and their derivatives. For $P_{L-1}(z)=\sum_{j<L}p_j z^j$ define
$$
 \langle\rho,\phi\rangle=\sum_{j<L}p_j\frac{\phi^{(j)}(0)}{j!}
 +\left\langle T(s),\frac{\phi(s)-\sum_{j<L}s^j\phi^{(j)}(0)/j!}{s^L}\right\rangle .
$$
The quotient is smooth, including at zero by Taylor's formula. Inserting $\phi(s)=1/(1-sz)$ gives exactly (1) in [the construction](proof.md), including the subtraction polynomial. Reality between the cuts gives real Taylor data. If a convention retains an overall phase it can be removed, or the real and imaginary moment rows can both be used.

The deformation supplies $H_F$ by the Radon integral. Substituting $x=\beta+\xi\alpha$ in the analytic region gives the arguments $\alpha+\beta/\xi$ in the construction. On the physical interval, $\xi-i0$ in the hard ratio at real $x$ gives the upper bank at the positive cut and lower bank at the negative cut. Holding the Radon coordinates fixed and taking $1/\xi+i0$ in (2) has the same signs, since at a cut $\operatorname{sign}x=\operatorname{sign}\beta$. Only the choice of bank matters for these distributional boundary values. For instance the positive rescaling of the imaginary regulator near either cut gives the same Cauchy boundary distribution and its derivatives, as also follows by integrating first against the smooth translated $\alpha$ tests in (1). The subtraction polynomial is handled before taking the boundary value. No hadronic dispersion reconstruction from the imaginary part is needed.
