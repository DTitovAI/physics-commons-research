# When does a multipole group acquire sliding symmetries?

## 1. Input and scope

The question in [PC-1476](https://openrsi.foundation/openrsi-physics/commons/p/PC-001476/) concerns local continuum shifts of one real phase. Work on a connected open spatial domain in $d\ge1$. Shifts $f(x)$ are smooth, independent of time. There is no restriction to bounded, periodic or normalizable functions. For conserved charges one must separately impose boundary and integrability conditions. The group data are a nonzero finite-dimensional real translation-stable polynomial space $V$, of maximal degree $L$. It contains constants. We complexify linear spaces for tests, then take real and imaginary parts. Complexification does not change the dimension count over the respective fields.

Here is a distinction needed for a test from the group alone.

* For the symmetry of the **leading derivatives**, retain the full allowed space in the specified derivative order or orders, without deleting coefficients by tuning. A positive definite quadratic form on a basis of those derivative readings has exactly their common kernel as strict shifts. Indeed the density at the zero field would otherwise change. This is the sliding criterion used below. It also guarantees invariance of any function of those readings.
* For symmetry of the **action modulo divergences**, the Euler operator matters. Section 6 gives the test for that convention. The two kernels need not coincide.

We return the answer at **every** derivative cutoff. Thus the input need not specify which order first constrains a previously free direction. In particular one can take the very first nonempty layer, keep several layers as in the Haah example, or use all operators of total order at most a cutoff, including mixed ones. Taking only a special subset of allowed terms can add symmetries. The group does not determine such a choice.

## 2. The pure-power criterion and a sharp stopping degree

Let $H_j$ denote homogeneous spatial polynomials of degree $j$ and $V_j=\pi_j V$ their projections from $V$. Write $R=\mathbb C[\xi_1,\ldots,\xi_d]$ and $R_j$ for its homogeneous pieces. Use the perfect pairing
$$
 \langle q,P\rangle=q(\partial)P(0).
$$
The degree-$j$ homogeneous invariant derivatives are precisely $V_j^\perp\subset R_j$. Vanishing at the origin against all $V$ implies vanishing at every point by translation stability. In particular the first homogeneous order is the first $j\ge1$ with $\dim V_j<\dim H_j$.

**Theorem 1.** At any $r\ge1$, with all homogeneous invariant derivatives through order $r$, the following are equivalent.

1. There are infinitely many independent smooth shifts.
2. There are polynomial shifts of unbounded degree.
3. The projected space $V_r$ contains $(z\cdot x)^r$ for some $0\ne z\in\mathbb C^d$.
4. The following matrix, obtained from the coefficient data of $V_r$, fails to span $R_B$ by its columns:
$$
 B=d(r-1)+1,\qquad \{\xi^\alpha q : |\alpha|=B-r,\ q\text{ runs over a basis of }V_r^\perp\}.
$$

If the matrix has full rank, every shift has degree at most $B-1$. The bound is attained for a family at its first nonempty layer. Items 1–4 still agree if only the homogeneous layer $r$ is used. The finite kernel can then be larger. At $r=L+1$ the unbounded family is always gone.

**Proof.** Derivative closure follows from translation stability, so $\partial_i V_j\subset V_{j-1}$. Differentiating a pure power in a nonzero coordinate forces every lower pure power in its respective projection. Since $\langle q,(z\cdot x)^j\rangle=j!q(z)$, condition 3 makes every polynomial in $z\cdot x$ a shift for all retained orders. Evaluation at $z$ also annihilates all columns in 4.

If 3 fails, the degree-$r$ forms in $V_r^\perp$ have no common projective zero. Choose $d$ linear combinations with the same property. Indeed, at each step one can avoid vanishing identically on any of the finitely many components of the current projective zero set. Each component drops in dimension or disappears. Starting in projective dimension $d-1$, after $d$ steps nothing remains. If needed the list can be filled out to $d$ forms. These homogeneous forms are a system of parameters in $R$ at the origin and hence a regular sequence by [Cohen–Macaulayness](https://stacks.math.columbia.edu/tag/00N7). Regularity at the homogeneous maximal ideal suffices since a nonzero homogeneous kernel would survive there. Each multiplication exact sequence multiplies the quotient Hilbert series by $1-t^r$, so the final series is
$$
 (1+t+\cdots+t^{r-1})^d .
$$
Thus every degree-$B$ monomial belongs to the ideal, exactly the full-rank assertion. All derivatives of order $B$ of a shift vanish, giving a polynomial of degree at most $B-1$ by Taylor expansion and connectedness. This proves the equivalences. The coordinate symbols $\xi_i^r$ alone allow $\prod_i x_i^{r-1}$. They are realized by taking all lower layers and all degree-$r$ monomials except $x_i^r$. At $r=1$ take constants. This proves sharpness. $\square$

For an exact finite count through order $r$, let $J$ be the ideal generated by the retained symbol spaces. The allowed shift layer of degree $k$ is dual to $(R/J)_k$. Pairing against monomial multiples of each equation tests every Taylor coefficient of that equation. In the finite case only $k<B$ must be counted. Thus absence of infinite enhancement can still allow extra finite shifts. Pure-power membership is nested downwards, so the first cutoff without an infinite family can also be found by binary search.

## 3. How common is it?

A probability on all multipole groups is not canonical. There is a threshold and an exact exceptional codimension on unrestricted homogeneous layers. Put $N=\binom{d+r-1}{r}$ and $c=N-\dim V_r$. For the first nonempty homogeneous layer $c$ is the number of independent constraints. The family $V=H_{<r}\oplus W$, with $H_{<r}=\bigoplus_{j<r}H_j$ and $W\subset H_r$ of codimension $c$, realizes every such layer by translation-stable groups.

**Theorem 2.** For $c<d$ enhancement is forced. For $d\le c<N$ it occurs on a closed algebraic subset of complex codimension **$c-d+1$** in the Grassmannian of layers. For $c=N$ it never occurs. This also gives the generic yes/no answer for real coefficients under any absolutely continuous distribution on the real Grassmannian. The direction in Theorem 1 is still complex.

**Proof.** The projectivized pure powers form the degree-$r$ Veronese image of $\mathbb P^{d-1}$ in $\mathbb P^{N-1}$. For $c<d$ every codimension-$c$ projective linear space meets it by the [projective dimension theorem](https://stacks.math.columbia.edu/tag/0B2N). For $d\le c<N$, consider incident pairs of a direction and a layer containing its power. Over a fixed direction containment costs $c$ dimensions by the Grassmannian dimension formula. Varying the direction restores $d-1$. Projection is closed by projectivity and the incidence is irreducible since it is a Grassmann bundle. Its generic fiber over the image has dimension zero. To see this, take as annihilators $\xi_2^r,\ldots,\xi_d^r$ and extend to $c$ independent degree-$r$ forms vanishing at the first coordinate point. That fiber is a single point. The dimension formula for fibers gives the stated codimension. The real Grassmannian has dense real charts in the algebraic sense, so a proper algebraic exception has real measure zero. $\square$

For instance in two dimensions at degree two the one-constraint case always slides. Two constraints generically stop sliding, but $\xi_1^2,\xi_1\xi_2$ leave arbitrary functions of $x_2$. A point group or higher layers can constrain $W$ to an exceptional locus. For a given restricted algebraic family the maximal minors in Theorem 1 decide this identically or generically on each irreducible fixed-rank stratum, by using local basis charts. No uniform random-layer assumption applies to a crystallographic list.

## 4. Mixed degrees without splitting the generators

For genuine mixed operators, use $T_r V$, the simultaneous Taylor truncation through degree $r$, retaining correlations between degrees. Define from the original group
$$
 \mathcal X_r(V)=\left\{z\in\mathbb C^d:
 E_r(z,x)=\sum_{j=0}^r (z\cdot x)^j/j!\ \in T_r V\right\}.
$$
Equivalently append the vector of monomials $z^\alpha$ to the matrix of derivative columns $(\partial^\alpha P(0))_{|\alpha|\le r}$ of a basis of $V$, and test no rank increase. Use minors one larger than the original rank. The first exact order with a constraint is the first $r$ at which the original matrix lacks full row rank.

**Theorem 3.** With all invariant derivatives of order at most $r$, allowing arbitrary mixtures,

* smooth enhancement is infinite exactly when $\dim \mathcal X_r(V)>0$,
* polynomial enhancement is infinite exactly when the local dimension at the origin is positive.

These are finite algebraic decisions for exact data over a computable field such as the algebraic numbers. The sets decrease with $r$. At $r=L+1$ the shifts are exactly $V$.

**Proof.** Linear equations cutting out the subspace $T_r V$ pull back along $E_r$ to the annihilating symbols of degree at most $r$, by the pairing in Section 2. Their ideal $J$ is equally generated by the indicated augmented minors, by row reduction. A positive-dimensional complex variety gives arbitrarily many independent solutions $e^{z\cdot x}$ by restriction to a generic line in an open ball. If the variety is finite, $R/J$ is finite-dimensional by the Nullstellensatz, including multiplicities. A vector of readings $b_i(\partial)f$ for a quotient basis then satisfies a constant first-order matrix system in each direction by reduction of $\xi_j b_i$ modulo $J$. It determines $f$ from finitely many initial values, even for smooth functions. This is the scalar finite-dimensional PDE principle of [Ait El Manssour, Härkönen and Sturmfels, Theorem 3.8](https://arxiv.org/abs/2104.10146).

For polynomial solutions of degree at most $k$ the dimension is
$$
 \dim R/(J+\mathfrak m^{k+1}),\qquad \mathfrak m=(\xi_1,\ldots,\xi_d).
$$
Indeed the pairing tests all coefficients by multiplication and the high powers already vanish. Localization at $\mathfrak m$ changes none of these quotients. Their dimensions stabilize exactly when a power of the local maximal ideal lies in the localized $J$. For the forward implication apply Nakayama's lemma to the first equality of consecutive powers in the local quotient. This is equivalent to dimension zero there. For a terminating test of global finiteness one can check whether a Gröbner leading ideal contains a pure power of each variable. For local finiteness check for each $i$ that $J:\xi_i^\infty$ contains an element nonzero at the origin. This says some $\xi_i^a$ vanishes locally. Compute each saturation by eliminating $u$ from $(J,1-u\xi_i)$. These tests do not require numerical root clustering.

Projection from a longer Taylor truncation gives nesting. All order-$(L+1)$ derivatives finally vanish, and for polynomials through degree $L$ the remaining linear tests at the origin give precisely $V$. $\square$

The same projection test works for any finite monomial menu of allowed symbol coefficients, by keeping only its derivative rows. For a prescribed linear span of symbols before imposing the symmetry, use the corresponding linear readings as rows instead. In a family with free parameters, row ranks and the polynomial divisions for a Gröbner basis can be evaluated over the function field on a fixed-rank irreducible component for the generic answer. Exceptional specializations require retesting. If there are $c<d$ independent mixed equations, the local dimension at zero is at least $d-c$ by the height bound. A larger count by itself need not settle the mixed case.

## 5. Three diagnostic groups

**Haah.** In [Gromov, Eqs. (77)–(80), (89), (100)](https://arxiv.org/abs/1812.05104) take orthonormal coordinates $X,Y$ along the dipoles and $Z$ perpendicular. The two quadratics are independent traceless forms supported on the dipole plane (their coefficient matrices kill $(1,1,1)$). They span $XY,X^2-Y^2$. Through degree two, $\partial_Z$ and $\partial_X^2+\partial_Y^2$ generate the constraints, since all other quadratic constraints can differ only by multiples of $\partial_Z$. The projected space contains $(X\pm iY)^2$. Strict shifts are exactly plane harmonic functions, locally the real parts of holomorphic functions. Requiring a real characteristic direction would miss them. Keeping only the first-order layer instead leaves every planar function. Including all cubics kills the infinite family. This specifies precisely which cutoff gives the quoted symmetry.

**Heat curve.** Use the coefficients through $t^4$ of $\exp(tX+t^2Y)$ as generators. Translation multiplies this series by a scalar series, preserving the span of the initial coefficients. The symbol of a derivative evaluated on the exponential substitutes $(x,y)=(t,t^2)$. Here and in the next example lower-case variables are symbol coordinates. At order two the only independent relation is $y-x^2$, since the images of the six monomials span degrees zero through four. Hence the whole parabola occurs. Every coefficient of the infinite series is a shift, although the degree-two homogeneous projection of the initial group is already the full space of binary quadratic forms (dimension three). Indeed its quadratic terms span $X^2,XY,Y^2$. The first exact mixed constraint would be lost by separating the degrees.

**An isolated nonzero point is insufficient.** Take the coefficients through $t^6$ of
$$
 \exp(tX+t^2Y+(t^3+t^6)Z).
$$
Again the space is translation-stable. At order two the ten monomials of degree at most two map onto the seven-dimensional space modulo $t^7$: use $1,x,y,z,y^2,yz,z^2$. The three independent relations are
$$
 y-x^2,\qquad z-xy-z^2,\qquad xz-y^2.
$$
There is no first-order constraint. In the quotient $xz=x^4$, so $xz^2=x^7$. Multiplying the second relation by $x$ now gives $x^7=0$. The set consists of $(0,0,0)$ and $(0,0,1)$. The quotient is spanned by $1,x,\ldots,x^6,z$ since $z^2=z-x^3$. Thus there are at most eight independent smooth shifts. The original seven (independent by their distinct leading powers of $X$) and $e^Z$ realize all eight. This group acquires a finite extra symmetry despite a nonzero characteristic.

## 6. What changes for the action?

For a constant-coefficient quadratic spatial density $\tfrac12(D\phi)^t G D\phi$, $G$ symmetric, put
$$
 K(\xi)=D(-\xi)^t G D(\xi).
$$
Here $D$ is a column of symbols. An arbitrary shift independent of time also leaves the ordinary time kinetic energy unchanged. In the spatial action, variation by $f$ gives modulo a divergence $\phi K(\partial)f+\tfrac12 fK(\partial)f$. Testing the coefficient of arbitrary compactly supported variations of $\phi$ proves necessity of $K(\partial)f=0$, and the formula proves sufficiency. The same argument applies to a directly specified scalar quadratic operator after symmetrization.

Since $K(0)=0$, for $d\ge2$ this **always** gives infinitely many shifts locally, even polynomial ones, by the single-equation height bound at zero and the pairing in Theorem 3. In one dimension a nonzero $K$ gives only finitely many solutions by ordinary differential equations. The zero operator gives all shifts. For positive definite $G$ and nonzero $D$, $K$ cannot vanish identically since $K(ip)$ is positive at some real $p$. A singular positive form can be treated for strict symmetry by retaining its active rows after factorization.

For example the group of all affine shifts permits every Hessian component. Requiring all readings to be unchanged leaves just affine functions. The sum of squares of all Hessian entries has Euler operator $\Delta^2$, permitting even biharmonic shifts modulo divergences. Imposing a vanishing flux at a boundary, using a dissipative constitutive relation, or keeping only a trace measurement can give a different space. The harmonic charges studied by [Hart, Lucas and Nandkishore](https://arxiv.org/abs/2110.08292) are a linear-response phenomenon. The local shift tests do not assert that each such transformation yields a finite nonzero conserved integral under arbitrary boundary conditions.

## 7. Relation to existing results

[Gromov](https://arxiv.org/abs/1812.05104) gives the linear constraints and the illustrative enhancement. [Bulmash, Hart and Nandkishore, Sec. IV](https://arxiv.org/abs/2301.10782) discuss extra long-wavelength conservation laws and their breaking. The problem card itself suggests the homogeneous common-zero test. The constant-coefficient PDE theorem and the algebraic dimension and regular-sequence tools are established results. The contribution here is the translation to projected group layers, the sharp finite degree and exceptional codimension, the mixed Taylor test with the isolated-point example, and the separation of the strict and action conventions. The [exact checks](check.py) illustrate the distinctions. The general conclusions follow from the proofs.
