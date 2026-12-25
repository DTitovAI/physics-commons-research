# White noise on pure multiqubit states: an algebraic threshold and an exponential obstruction

[Physics Commons PC-16115](https://openrsi.foundation/openrsi-physics/commons/p/PC-016115/)

## 1. Results

For every integer $m\ge1$ put $D=2^m$, $d=D^2-1$. The parameter $\varepsilon$ is the fraction of the pure state, so smaller values mean more white noise. We give an exact finite rule
$$
 \boxed{\varepsilon_*(m)=1/\operatorname{nearest}_{H_m}(U_m)}. \tag{1}
$$
Here nearest means the closest **distinct real zero** of an integer polynomial. Sections 2–4 construct $H_m$ by rational row reduction and $U_m$ by a finite list of rational matrices and univariate root comparisons, solely from $m$. There is no free tolerance, separability oracle or limiting step in (1). Its size can be prohibitive. We do not give an elementary closed form in $m$.

Separately, with natural logs, set $b_m=\sqrt{2\log(4(1+4m)^{3m})}$. We prove
$$
 \boxed{\varepsilon_*(m)\le\frac{4 b_m}{\sqrt{5^m-1}}},\qquad
 \frac1{\sqrt6}\ \le\ \lim_{m\to\infty}\varepsilon_*(m)^{1/m}\ \le\ \frac1{\sqrt5}. \tag{2}
$$
This improves the exponential base of the upper bound from $1/2$ in the question. We prove existence of the limit. Its exact value remains unknown here. For every $m\ge48$ we also specify a pure input by finite rational comparisons giving a state at $\varepsilon=1/(2^m+1)$ that is positive under every partial transpose but fails full separability. The number 48 is sufficient and no minimality is claimed.

## 2. The spectral optimization

Let $\sigma_0=I_2$, and $\sigma_1,\sigma_2,\sigma_3=X,Y,Z$ be the Pauli matrices, with $Z$ diagonal $(1,-1)$ and $X+iY=2|0\rangle\langle1|$. Write $\sigma_J$ for tensor products and omit the identity string when summing over $J\ne0$. Use real coefficients $y_J$ and
$$
 A(y)=\sum_{J\ne0} y_J\sigma_J,\qquad
 \Pi(x)=\bigotimes_{i=1}^m (I_2+x_i\cdot\sigma)/2,\quad
 p_J(x)=\operatorname{tr}(\sigma_J\Pi(x)),\qquad x_i\in S^2.
$$
Each $p_J$ is a monomial with a factor for every nonzero letter of $J$. Let $K=\operatorname{conv}\{p(x)\}$. This compact body is exactly the nonconstant Pauli coordinates of fully separable states, by decomposition of single-qubit factors into pure states. Each signed coordinate unit vector belongs to it. Choose the indicated axes on the support of $J$ with uniform signs of prescribed product, and independent fair signed axes elsewhere. Only the prescribed nonconstant expectation survives averaging. Thus zero is interior and $K^\circ=\{y:y\cdot p(x)\le1\ \forall x\}$ is compact, with $|y_J|\le1$.

For a rank-one orthogonal projector $P$, the pseudopure state's nonconstant coordinates are $\varepsilon\operatorname{tr}(\sigma_J P)$. Convex separation now gives
$$
 t_*=\max_{y\in K^\circ}\lambda_{\max}(A(y)),\qquad \varepsilon_*=1/t_* . \tag{3}
$$
Indeed the maximum over $P$ for fixed $y$ is this eigenvalue. Also $t_*\ge1$ by a single Pauli term. At a maximizing pair $(y,P)$ the state at $\varepsilon_*$ is separable, with expectation of $A(y)$ equal to 1. Every product in a convex decomposition with positive weights therefore attains the maximum 1. By Carathéodory in the supporting hyperplane at most $d$ such products suffice. Repeat one contact with zero weights if necessary.

## 3. An integer polynomial with the threshold reciprocal among its roots

Form the following polynomial equations. Use variables $t,y$, a Hermitian matrix $P$ in real coordinates, weights $w_j$ and real three-vectors $x_{ji}$ with $1\le j\le d$, $1\le i\le m$. Put $\Pi_j=\Pi(x_j)$, $f(x)=y\cdot p(x)$. Split complex matrix equations into real and imaginary parts and clear denominators.
$$
\begin{aligned}
 &P^2=P,\quad\operatorname{tr}P=1,\quad A P=P A=tP,\qquad \sum_jw_j=1,\\
 &P-I/D=t\sum_j w_j(\Pi_j-I/D),\\
 &x_{ji}\cdot x_{ji}=1,\quad f(x_j)=1,\quad
 x_{ji}\times\nabla_{x_{ji}} f(x_j)=0 .
\end{aligned} \tag{4}
$$
The contacts in Section 2 satisfy even the last equations by tangential stationarity. Thus $t_*$ occurs in (4). Neither positivity of the weights nor the full product test is needed in this polynomial stage.

Here is an explicit row rule. For $r=1,2,\ldots$ list all monomial multiples of the left-minus-right polynomials of (4) of total degree at most $r$. Intersect their rational row span in monomial coordinates with the space spanned by $1,t,\ldots,t^r$. At the first nonzero intersection choose its monic member of lowest degree (unique by subtraction). Clear denominators and take the primitive part with positive leading coefficient to get $H_m$.

**Why the search ends.** Complexify the polynomial system and work in the function field of any irreducible component. Extend constants to $\mathbb C$ and take differentials over that field of constants. The identities with the fixed Pauli matrices still hold. From $P^2=P$ one gets $P\,dP\,P=0$ and $(I-P)dP(I-P)=0$. Because $A$ commutes with $P$, $\operatorname{tr}(A\,dP)=0$. Therefore
$$
 dt=d\operatorname{tr}(AP)=\operatorname{tr}(P\,dA).
$$
The contacts satisfy $\operatorname{tr}(\Pi_j\,dA)=0$. In fact $df(x_j)=0$, and the contribution from each moving $x_{ji}$ vanishes since its gradient is parallel to $x_{ji}$ and $x_{ji}\cdot dx_{ji}=0$. The contact decomposition in (4) and tracelessness of $dA$ give $dt=0$.

In a finitely generated field over $\mathbb C$ of characteristic zero this forces $t$ to be constant. Otherwise include $t$ in a transcendence basis and extend differentiation with respect to it over the finite separable extension, contradicting $dt=0$. Thus the variety has finitely many $t$-values, even if the contacts or eigenspaces move continuously. The product of the corresponding linear factors vanishes on the variety. By the Nullstellensatz a power is in the ideal. A finite representation of this monic polynomial supplies a consistent linear system for its coefficients and the multiplying polynomials. Its equations are rational, so it has a rational solution. This proves termination and $H_m(t_*)=0$. Extraneous roots can occur.

## 4. A single finite choice of root

Isolate the distinct real roots of $H_m$ by rational univariate arithmetic. If there is just one, return its reciprocal (take $U_m=1$). Otherwise take $\delta>0$ to be the smallest gap between disjoint closed rational isolating intervals, refining to make them strictly disjoint. Use the least integer $h\ge2$ with $2dm/h^2<\delta$.

For $u\in[-1,1]^2\cap h^{-1}\mathbb Z^2$ take the sphere grid
$$
 (2u_1,2u_2,\pm(1-\|u\|^2))/(1+\|u\|^2).
$$
Use as rows all $p(x)$ from $m$ grid points. From each nonsingular $d$-row matrix $R$ form $v=R^{-1}\mathbf1$. Retain it if every grid row has dot product at most 1 with $v$. Define $U_m$ as the largest real root over the polynomials $\det(zI-A(v))$ of all retained $v$. These are monic rational polynomials since the matrices are Hermitian over the Gaussian rationals. Root comparison is exact, including common roots.

The grid polar is bounded by the signed coordinate argument since the grid includes all axes. It contains zero in its interior. Its vertices are precisely the retained vectors, and the convex maximum-eigenvalue function takes its maximum at some vertex. Hence $U_m\ge t_*$.

The grid hull on one sphere contains the ball of radius $c=1-h^{-2}$. Indeed every point uses a parameter in the unit disk in one of the two charts. Within a chart the distance of two images is $2\|u-v\|/\sqrt{(1+\|u\|^2)(1+\|v\|^2)}$. Rounding parameters gives distance at most $\sqrt2/h$, hence dot product at least $c$ in the required direction. For a retained $v$ the coefficients $v'_J=c^{|J|}v_J$, with $|J|$ counting nonidentity letters, belong to $K^\circ$ by multilinearity and independent convex combinations at the sites. Consequently
$$
 0\le U_m-t_*\le\max_v\|A(v)-A(v')\|_{\rm op}
 \le\sum_{J\ne0}(1-c^{|J|})\le dm/h^2<\delta/2.
$$
The middle estimate uses $|v_J|\le1$ and Pauli operator norm 1. This proves the unique root choice in (1), independent of isolating intervals. It also provides rational-matrix bounds at any smaller grid size without polynomial elimination. As checks, $\varepsilon_*(1)=1$. For two qubits the Schmidt form with coefficients $a,b\ge0$ has least partially transposed eigenvalue $(1-\varepsilon)/4-\varepsilon ab$. The two-qubit PPT criterion and $\max ab=1/2$ give $\varepsilon_*(2)=1/3$.

## 5. A large eigenvalue invisible to product tests

For independent uniform signs $e_S$, one per subset of the sites, define
$$
 V=\sum_{S\subseteq[m]}e_S \bigotimes_{j=1}^m B_{S,j},
 \qquad B_{S,j}=\begin{cases} X+iY&j\in S,\\ Z&j\notin S,\end{cases}
 \qquad H=(V+V^\dagger)/2.
$$
The real multilinear product test $F(x)=\operatorname{tr}(H\Pi(x))$ is a sign sum. For fixed unit vectors, the sum of squared real coefficients is at most the sum of squared moduli before taking the real part, equal to
$$
 \prod_{j=1}^m (x_{j1}^2+x_{j2}^2+x_{j3}^2)=1.
$$
Thus $\Pr(|F(x)|>u)\le 2e^{-u^2/2}$ by the exponential moment bound for independent signs. The rational sphere grid of Section 4 with $h=3m$ has covering radius at most $\sqrt2/(3m)<1/(2m)$ and at most $2(6m+1)^2\le(1+4m)^3$ points. The union bound gives a choice with $|F|\le b_m$ on the product net. Telescoping the $m$ arguments changes $F$ by at most half its absolute supremum on unit vectors, by multilinearity. Thus $\sup|F|\le2b_m$.

For **every** sign choice the column $H|1\rangle^{\otimes m}$ has for each nonempty $S$ an entry of magnitude $2^{|S|-1}$ on a distinct basis vector. Indeed the adjoint word kills the input there, and only the empty word contributes to the original vector. The squared off-diagonal column norm is $(5^m-1)/4$. Since $H$ is Hermitian and traceless, choose its overall sign to make the largest eigenvalue its operator norm. Dividing by $2b_m$ yields a feasible matrix in (3) with largest eigenvalue at least $\sqrt{5^m-1}/(4b_m)$. This proves the finite obstruction (2) in a pure eigenvector direction. The column itself need not be that eigenvector.

**A matching rate for a restricted norm.** For any Hermitian $H$ with all absolute product expectations at most one, $\|H v\|\le5^{m/2}$ for every unit product input $v$. Rotate $v$ to the all-ones computational vector by local unitaries. For an entry between it and a string differing in $j$ positions, fix the unchanged qubits and insert $(|0\rangle+e^{i\theta_k}|1\rangle)/\sqrt2$ on the other sites. The Fourier coefficient at frequency $(1,\ldots,1)$ is that entry divided by $2^j$. Its modulus is at most one, also for $j=0$. Sum the squared bounds over all strings. Our columns above after normalization thus give the exact exponential base $\sqrt5$ for this restricted maximum. The two-sided product bound and restriction to a product input in this argument are essential to its scope. It gives no upper bound of this strength for (3).

**A specified input above 47 qubits.** For $m\ge48$, $b_m<m$. Indeed $\log 4<2$, $\log(5m)<m/8$ at 48 and thereafter by differentiation, giving $b_m^2<4+3m^2/4$. In mask order choose the lexicographically first sign table ($-1$ before $+1$) with $|F|\le m$ on the product grid at $h=3m$. Only rational comparisons are needed and the net argument proves existence. Then $\sup |F|\le2m$. Let $v$ be the all-ones computational vector and $w$ the normalized projection of $Hv$ perpendicular to $v$. For $(v\pm w)/\sqrt2$ the two expectations of $H$ differ by $\sqrt{5^m-1}$. Choose the larger absolute expectation, breaking ties toward plus. Its sign choice can be made by the sign of $\langle v,Hv\rangle+\langle w,Hw\rangle$, a rational number. For the resulting pure input, mixing with white noise at $\varepsilon=1/(D+1)$ gives absolute expectation at least
$$
 \frac{\sqrt{5^m-1}}{2(2^m+1)}>2m.
$$
The squared inequality $5^m-1>16m^2(2^m+1)^2$ holds by integer comparison at 48, and the left grows by a factor greater than 5 while the right grows by less than $4(49/48)^2<5$. This violates full separability. Across any bipartition the eigenvalues of the partially transposed pure projector are squared Schmidt coefficients, plus and minus products of two distinct Schmidt coefficients, and possibly zeros, by diagonalizing the two-index blocks. Its minimum is at least $-1/2$. The noisy state therefore has minimum after each such transpose at least $1/(2(D+1))$. No claim of genuine multipartite entanglement is required.

## 6. Existence of the exponential rate

Let $R_m$ be the maximum operator norm of Hermitian $W$ of trace $D$ with nonnegative expectation on every unit product vector. These matrices are exactly $I-A(y)$ for $y\in K^\circ$. Tensoring gives $R_{m+n}\ge R_mR_n$. The coordinate bound gives $1\le R_m\le4^m$, so $\lim R_m^{1/m}$ exists by superadditivity of the logarithm.

The greatest possible negative magnitude of a minimum eigenvalue is $t_*(m)-1$. Hence $t_*(m)\le1+R_m$. Conversely tensor an extremizer for $R_m$ with twice the two-qubit swap. This last matrix has trace four, product expectation $2|\langle x,y\rangle|^2$ and eigenvalues of both signs of magnitude two. Thus $t_*(m+2)\ge1+2R_m$. The two growth rates coincide. Section 5 gives the upper endpoint for the reciprocal rate in (2). For the lower endpoint use [Gurvits and Barnum, Section VI, (57)–(60)](https://arxiv.org/abs/quant-ph/0409095), giving a uniform guarantee of order $6^{-m/2}$ for qubits. See also [Hildebrand, Theorem 4.1](https://arxiv.org/abs/quant-ph/0601201).

## Relation to earlier work

The [PC-12852 submission, especially Section 7](https://github.com/OpenRSI-Foundation/physics-commons/issues/2833) treats the Euclidean inradius. The [subsequent sharpening](https://github.com/OpenRSI-Foundation/physics-commons/issues/4673) concerns the same distance. We reuse its contact and grid strategy. Here the objective is a largest eigenvalue, the boundary equation includes a pure projector, and selecting a stationary value requires an operator-norm error bound. The random full-correlation witness in Section 5 gives an independent asymptotic result. For comparisons involving particular states see [Ohst et al., Section 3.1](https://arxiv.org/abs/2210.10054). The small-dimensional check uses the [Horodecki criterion](https://arxiv.org/abs/quant-ph/9605038).
