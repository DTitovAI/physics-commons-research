# Characteristic factors at fixed nonzero momentum in polynomial curvature gravity

Consider the real four-dimensional action with curvature terms $R f(\ell^2\Box)R+C_{abcd}g(\ell^2\Box)C^{abcd}$, with polynomial $f,g$ and no Einstein or cosmological term. We work to quadratic order about Minkowski spacetime. Choose dimensionless spatial momentum of magnitude $k>0$ along direction 3, and set $z=\omega^2-k^2$. The local scalar statement below includes polynomial coefficients of arbitrary finite degree, zeros away from the light cone, and common factors. It concerns the linear equations modulo linearized diffeomorphisms at this momentum.

## Scalar invariant factors

Use the regular Fourier gauge $h_{3a}=0$. Its gauge-fixing system has constant nonzero diagonal entries proportional to $k$ and so works at every frequency. Write $X=h_{00}$ and $Y=h_{11}=h_{22}$. The scalar-sector Hessian is
$$
 B=2f(z)\,v v^T+(2/3)g(z)\,t t^T,\qquad
 v=(k^2,2z)^T,\quad t=(k^2,-z)^T .
$$
Indeed the linearized scalar curvature is $-k^2X-2zY$. Away from $z=0$, the spin-two and transverse scalar projectors have Hessian coefficients $z^2g(z)$ and $6z^2 f(z)$ respectively. The linearized Weyl-squared invariant on transverse-traceless tensors follows from $C^2=E_4+2R_{ab}R^{ab}-2R^2/3$ and $R_{ab}^{(1)}=-zh_{ab}/2$. In Fourier space each form factor multiplies the corresponding invariant by its scalar value, so the linearized Gauss–Bonnet cancellation holds at each momentum. On the scalar basis $z^2P_s^0$ gives $(k^2X+2zY)^2/3$ and $z^2P^2$ gives $2(k^2X-zY)^2/3$. Polynomial equality extends the regular Hessian to the null cone. Each of the two real helicity-one factors is proportional to $k^2zg$, each helicity-two factor to $z^2 g$.

If at least one form factor is nonzero, take $h=\gcd(f,g)$ monic, $F=f/h$, $G=g/h$. Define $\delta=1$ when $G(0)+3F(0)=0$, and zero otherwise. The two scalar Smith invariant factors, up to constant units, are
$$
 d_1=h z^\delta,\qquad d_2=z^{2-\delta}fg/h.
$$
If exactly one form factor vanishes identically, the nonzero reduced form factor is a unit, $\delta=0$, and the pair is $(h,0)$. A zero invariant leaves one direction undetermined by these quadratic equations. If both vanish identically, the pair is $(0,0)$ and both scalar directions are undetermined at this order. Constant nonzero factors are algebraic constraints.

To prove the formula, the entries of $3B/(2h)$ are $k^4(G+3F)$, $k^2z(-G+6F)$ and $z^2(G+12F)$. An irreducible polynomial other than $z$ dividing every entry would divide both $F$ and $G$, by subtracting the first two combinations after inverting units. This contradicts coprimality. If the first combination vanishes at $z=0$, then $F(0)\ne0$ and the middle combination has order exactly one, giving the displayed gcd. The determinant is $12 k^4 z^2fg$. Determinantal divisors give $d_1,d_2$, including rank one. The Smith transformations have constant determinants over the polynomial ring. Substitution $z=\omega^2-k^2$ preserves invertibility and the divisibility chain over the frequency ring. The proof applies over any characteristic-zero real coefficient field containing $k$, with the rational field sufficient for the certificate.

## The tuned null pair has opposite kinetic signs

Suppose $f(0)g(0)\ne0$. The generic scalar null factors have orders $(0,2)$, admitting a generalized time solution proportional to time times a null-frequency oscillation. Exactly when $g(0)=-3f(0)$ these orders become $(1,1)$. At the tuned point the block vanishes on the whole two-dimensional scalar polarization space. Its derivative in $z$ is
$$
 B'(0)=\tfrac23\begin{pmatrix}
 k^4(g'(0)+3 f'(0)) & 9k^2 f(0)\\
 9k^2 f(0) & 0
 \end{pmatrix}.
$$
Its determinant is $-36 k^4 f(0)^2$. The residue of the simple matrix pole $B^{-1}$ at $z=0$ is $B'(0)^{-1}$ and has one sign of each kind. Using $\omega$ at the positive root multiplies the slope by $2k>0$. The signature is invariant under any real nonsingular field congruence regular there, since $B(0)=0$. This distinguishes two ordinary null oscillations of opposite residue sign from a single generalized null chain. Independent left and right Smith operations classify the equations; the residue signs follow from the original symmetric Hessian.

For $g=1$ and $f=z+a$, the critical value is $a=-1/3$. The opposite-sign matrix at $k=1$ is $\left(\begin{smallmatrix}2&-2\\-2&0\end{smallmatrix}\right)$. The control $a=1/2$ gives monic scalar factors $(1,z^2(z+1/2))$. The tuned pair is $(z,z(z-1/3))$. The official verifier recomputes both full curvature contractions and the polynomial invertible reductions for this example. [Certificate](submission/certificate.json) · [Submitter’s benchmark output](check_output.txt)

## Literature and scope

Tachinami, Tonosaki and Sendouda already obtained the exceptional split in the pure four-derivative theory. Their Appendix D sets the Einstein coefficient to zero. With their coefficients $f=\beta$ and $g=-\alpha$, their condition $\alpha=3\beta$ is exactly $g+3f=0$. At nonzero spatial momentum their Eq. (D7) gives two ordinary scalar wave equations at the tuning, and Eq. (D8) gives a repeated wave operator in the generic case. They also describe the underdetermined single-invariant limits after Eq. (D6). Our result extends this constant-coefficient statement to arbitrary polynomial form factors and common factors, and computes the tuned symmetric residue. [Tachinami, Tonosaki and Sendouda, Appendix D, Eqs. (D6)–(D8)](https://arxiv.org/pdf/2102.05540#page=16)

Do Vale gives the flat quadratic operator for polynomial form factors, resolves it with the Barnes–Rivers projectors, and studies pole energies in six- and eight-derivative gravity. Those projectors resolve the blocks off the cone and contain factors of inverse four-momentum squared. In the pure curvature-quadratic limit the corresponding spin weights here are proportional to $z^2g$ and $z^2f$. Their product alone leaves the scalar invariant divisors at $z=0$ undetermined. Our gauge eliminates components using the nonzero spatial momentum only, so its scalar matrix stays polynomial across that cone. The opposite signs in the tuned example follow from the negative determinant of the derivative of this real symmetric matrix at the cone. [Do Vale, Sec. II](https://arxiv.org/html/2508.07508v2)

Aguilar, Asorey, Muñoz and Pardina give a sixth-order perturbation analysis, including explicit scalar equations on Minkowski space and an Einstein term. A sixth-order example as such is prior art. The example here specializes pure form factors to $g=1$, $f=z+a$, classifies the exceptional value and evaluates the residue on the two simple null factors. Equivalence to a nonlinear Einstein–Hilbert action plus auxiliary matter fields on general backgrounds remains open here. [Aguilar et al., Sec. IV.1](https://arxiv.org/html/2609.25387v1)

The separate covariant scalar and tensor propagators and pure four-derivative limits have a long history. In the constant-coefficient, four-dimensional case the cancellation reduces, up to the Euler density, to a multiple of $R^{ab}G_{ab}$. The fourth-order exceptional coupling also occurs in the Cauchy-constraint treatment of Schimming and collaborators. Bellorín et al. analyze generic second-order poles in the purely quadratic limit. The contribution here is the full polynomial divisibility pair for the gauge-regular scalar equations, the resulting necessary and sufficient splitting test after removal of common factors, and its real residue signature. A curved-background nonlinear field equivalence, including rank-changing metrics, remains outside the result. [Fourth-order Cauchy constraints](https://www.sciencedirect.com/science/article/abs/pii/S0960077902000905) · [Bellorín, Bórquez and Droguett, §3.2](https://arxiv.org/html/2511.15474) · [General curvature form factors](https://arxiv.org/abs/1308.2319) · [Barker and Glavan on pure scalar curvature squared](https://arxiv.org/abs/2510.08201) · [Belenchia et al. on the broader reformulation problem](https://arxiv.org/abs/1612.07749)
