# Precision bounds for the full roof and the pure phase minimum

Use the notation of [the main proof](proof.md), with $s=d^2$ and entropy in bits. In addition to $E_F(\rho_p)$, let $\epsilon_d(p)$ be the **pure** minimum subject to $|c_i|^2=p_i$. This function is optional in the problem and generally differs from the roof. The following construction addresses both everywhere, even when the entropy is singular at a zero eigenvalue.

**Theorem.** For either function $V$ there is an increasing sequence $V_m$ of semialgebraic functions of all populations, with
$$0\le V(p)-V_m(p)\le 4d\,2^{-m}\qquad(m\ge1).$$
One obtains an exact series by summing the increments from $V_0=0$. For fixed $d$ and rational $p$, a value interval of width $2^{-b}$ can be computed in polynomial bit time in $b$ and the input bit length. The exponents can be enormous. This concerns dependence on requested precision at fixed dimension. The construction avoids an exponentially fine mesh in the precision parameter. It also gives feasible near minimizers, global lower witnesses for the roof and a limit selecting an exact minimizer. There is no claimed rate on coordinates of exact minimizers.

## 1. One-sided rational entropy without a spectral floor

For $x\in[0,1]$ and $q=1-x$, use
$$I(x)=-x\ln x=\int_0^1 \frac{xq}{x+qt}\,dt.$$
At $x=0$ the value is zero, the integrand being defined as zero for positive $t$. Omitting $[0,2^{-m}]$ loses at most $2^{-m}$ since the integrand is at most one.

For $j=1,\dots,m$ put $a=2^{-j}$, $D=x+3aq/2$, $z=aq/(2D)\in[0,1/3]$. Replace the integral over $[a,2a]$ by
$$R_{jm}(x)=\frac{axq}{D}\sum_{k=0}^{m-1}\frac{z^{2k}}{2k+1}.$$
Indeed the change $t=3a/2+au/2$ gives the mean of $(1+zu)^{-1}$ over $[-1,1]$ times the prefactor. Odd terms cancel. The missing even terms are at most $(9/8)9^{-m}$ times the prefactor. All prefactors sum to at most $I(x)$. The sum $R_m=\sum_jR_{jm}$ increases with $m$.

For the logarithm conversion use
$$U_m=2\sum_{k=0}^{m-1}\frac{3^{-2k-1}}{2k+1}+
 \frac{3}{4(2m+1)}9^{-m}.$$
The atanh series at $1/3$ gives $0\le U_m-\ln2\le(3/4)9^{-m}$. The final term uses the smallest omitted denominator for the entire remaining geometric tail, so $U_m$ decreases. Define $g_m=R_m/U_m$. From $\ln2>2/3$, $I(x)\le 1/e<1/2$,
$$0\le -x\log_2 x-g_m(x)
 \le \frac{2^{-m}+(9/8)9^{-m}I(x)}{\ln2}
 +\frac{(3/4)9^{-m}I(x)}{(\ln2)^2}
 \le 4\,2^{-m}.$$
All denominators stay strictly positive even at zero. Each term in $R_m$ can use the denominator $D^{2m-1}$, giving a common denominator of degree $m(2m-1)$ and numerator degree at most one larger. This is a rational scalar approximation. No operator monotonicity is required.

## 2. Two fixed-variable minimizations

For each unit seed $c$ use nonnegative variables $\lambda_1,\dots,\lambda_d$ and the polynomial identity in $T$
$$\prod_i(T-\lambda_i)=\det(TI-B_cB_c^\dagger).$$
Equate coefficients. This enforces the complete eigenvalue list with multiplicities. Set $G_m(c)=\sum_i g_m(\lambda_i)$. It is independent of their order.

* For the phase question take $V_m=\min G_m(c)$ with $|c_i|^2=p_i$.
* For the roof take $V_m=\min\sum_{j=1}^s w_j G_m(c^{(j)})$ over unit seeds, $w_j\ge0$, $\sum_j w_j=1$, $\sum_j w_j |c_i^{(j)}|^2=p_i$ for all $i$. Section 1 of the main proof reduces both continuous roofs to at most $s$ seeds by the same linear dependence argument.

The feasible sets are compact and independent of $m$. The scalar bound proves the theorem's brackets and monotonicity. An optimizing tuple at level $m$ has true cost at most $V_m+4d2^{-m}$. For the roof use all $d^2$ twirl images of each seed with weights $w_j/d^2$. A phase solution already gives an individual pure state.

For a specified exact limit choose the lexicographically least minimizing tuple in real coordinates at each level, ordering eigenvalues. Use successive minimization on compact sets. Start with a closed box enclosing all coordinates. Subdivide by bisecting each side. Choose the first closed child in a fixed order containing infinitely many tuples of the sequence, and repeat within it. Such a child exists by finite covering. The nested boxes select exactly one point. It is the limit of a subsequence with indices tending to infinity, hence feasible and optimal by continuity and the error bound. This rule is a mathematical limit. The finite value algorithm does not test infinite recurrence.

For a global affine lower witness for the roof, choose any rational $r<V_m(p)$. The convex hull of $(q(c),G_m(c))$ is compact. Its sum with the nonnegative vertical ray is closed. Strictly separate $(p,r)$ below this epigraph. The vertical coefficient must be nonzero since the epigraph contains $(p,V_m(p))$. Normalize and absorb the constant into the coefficients using $\sum q_i=1$. Thus there exists $y$ with $y\cdot p>r$ and $y\cdot q(c)\le G_m(c)$ for every unit seed. The latter is a lower bound on pure entropy. The diagonal Bell operator with entries $y$ therefore works on all pure states, also when $p$ has zeros. This existence statement is itself a real algebraic search with a universal seed quantifier and no assumption of dual attainment at a face.

## 3. Dependence on precision

Write real and imaginary parts explicitly. The real and imaginary parts of the fixed Weyl root and any fixed radicals are algebraic, so use defining polynomials and rational isolating intervals with a constant number of extra variables. Clearing the positive denominators in each trial comparison $V_m\le t$ gives polynomial tests of degree $O_d(m^2)$. Construct integer coefficients by multiplying the stated factors and clearing rational constants. Each dyadic index is at most $m$, each exponent at most $2m$, and there are polynomially many such factors of polynomial bit length. Products and sums have polynomial bit length as well, including the logarithm conversion. Expansion has polynomially many monomials because the number of real variables depends on $d$ alone. In particular no new variable per quadrature node is used.

Apply fixed-variable real quantifier elimination, for example [Basu, Theorem 2.27](https://arxiv.org/abs/1409.1534), with integer coefficients. The number of variables and blocks is fixed, so both arithmetic count and intermediate bit lengths are polynomial in $m$ and input bit length. This gives the semialgebraic description with $p$ free and the decision bound with $p$ specified. For a requested $b$ choose $m=b+\lceil\log_2(8d)\rceil$. Bisect $[0,d]$ to width $2^{-b-1}$ for $V_m$ and enlarge the upper endpoint by $4d2^{-m}$. This proves the bit bound for the value. At rational input, sample points of a feasible polynomial system can be specified by real algebraic data. One may use any feasible cost below a strict bisection upper bound, including equality at the bound if it is attained. The extra cost allowance is then the bisection width.

## 4. Explicit phases on noncollinear qutrit triples

The determinant argument of [Qian and Yu, Section 6](https://github.com/QingyunQian/OpenProblemHunter/blob/fde58def0af725d67a23e68f8ed106564e327430/problems/PC-090485-bell-roof/proof.md) also gives the **pure phase minimum outside** their triangle region as follows. For any three noncollinear labels in $\mathbb Z_3^2$, translate one label to zero by a common left Weyl. Absorb scalar phases into the coefficients. The other two Weyls have cube one and commute up to a primitive cube root. Diagonalize one. The other cycles its three one-dimensional eigenspaces, and the phases of the basis vectors may be chosen to remove the cycle weights since their product is one. Up to ordering, the matrix before division by $\sqrt3$ is $z_1 I+z_2 X+z_3 Z$ or its version with $Z^{-1}$. Its determinant is $\sum_i z_i^3$.

The six ordered differences are distinct. By Weyl orthogonality the marginal purity is $P=(2-\sum p_i^2)/3$. The minimum modulus of the determinant before scaling is
$$D=\max(0,2\max_i p_i^{3/2}-\sum_i p_i^{3/2}).$$
It is attained by orienting the three complex cubes as a closed triangle if possible, and otherwise placing the two shorter segments opposite the longest one. Take cube roots. The eigenvalues giving $\epsilon_3(p)$ are precisely the three roots of
$$T^3-T^2+\tfrac12(1-P)T-D^2/27=0.$$
Use their Shannon entropy. To verify minimality, vary the eigenvalue product at fixed trace and purity. For distinct positive roots the entropy derivative in that product is minus the second divided difference of $\log_2$ at the roots, which is positive by concavity. This follows by differentiating the cubic, with each root derivative equal to the reciprocal product of its two differences. The product values from phases form an interval by connectedness. Repeated roots and zeros follow by continuity, including a singleton interval. This formula is for the phase problem. Outside the triangle it does not assert equality with the convex roof.

The rational approximation here is elementary. [Fawzi, Saunderson and Parrilo](https://arxiv.org/abs/1705.00812) give context on rational approximations of matrix logarithms. No claim of first use of quadrature or of real algebraic optimization is made.
