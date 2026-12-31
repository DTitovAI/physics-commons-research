# Cubic and coupled shear bounds for three-dimensional polycrystals (partial result)

**PC-91524.** All energies use the Frobenius metric and the convention $C_{\rm iso}=3\kappa P+2\mu D$. The set in question is the **norm closure** for unrestricted periodic textures. All bounds refer to that set. No assumption on the statistics of rotations is made.

## 1. Results and interpretation

For cubic eigenvalues $a,x,y$ of multiplicities $1,2,3$ the upper shear endpoint is exactly $(2x+3y)/10$ in the norm closure. Small rotation mixtures attain it in the limit. Inequality (10) improves the lower trace estimate strictly for $x\ne y$. For a scalar deviatoric block with hydrostatic coupling, (11) encloses both shear endpoints with a common quadratic correction at weak coupling, uniformly in the admissible bulk modulus.

Sections 1–6 also give a countable limit representation. Its approximations still encode optimization over textures. It gives no explicit new general endpoint bounds or certified stopping rule.

Take $V=\mathrm{Sym}(3)$, $h=I/\sqrt{3}$, $P=h\otimes h$, $D=I_V-P$, $a=3\kappa$ in the specified Hill interval and
$$
 L=1+\mathrm{Tr}_V(C+C^{-1}),\qquad T(t)=aP+2tD.
$$
Work in fixed consistent numerical units. The bounds $L^{-1}I_V\le C_R,C_R^{-1}\le L I_V$ hold for every rotation. We use $0\le t\le L/2$. Given a closed subinterval $J$ in this range, define the explicitly algebraic numbers $W_N(J)$ by Sections 3–5. Put
$$
 {\cal T}(J):\qquad
   \text{for every integer }k\ge1\text{ there is an integer }N\ge2
   \text{ with } W_N(J)<1/k .                                      \tag{1}
$$
For a singleton $J=\{t\}$ use evaluation at $t$. The resulting limit representation is
$$
 \begin{split}
  \mu_{\min}(a)&=\inf\{s\in\mathbb Q\cap[0,L/2]:{\cal T}([0,s])\},\\
  \mu_{\max}(a)&=\sup\{s\in\mathbb Q\cap[0,L/2]:{\cal T}([s,L/2])\}.
 \end{split}                                                       \tag{2}
$$
Equivalently each test says the indicated closed interval meets the shear section. There is no ambiguity at equality. These are cuts of the real line by inequalities solely in $C,a$ and prescribed scalar thresholds. The tests can use integer powers instead of comparing roots. Section 6 gives a way of recovering approximating textures for either endpoint from the same moments.

The finite conclusions claimed here are as follows.

* For a cubic crystal with eigenvalues $a,x,y$ on the scalar, diagonal deviatoric and off-diagonal spaces in some frame, the **exact upper endpoint** is $(2x+3y)/10$. Section 7 constructs the Voigt endpoint, including a bound on the accumulated error.
* If the deviatoric block is scalar $B$ and the hydrostatic to deviatoric coupling has length $U$, Section 8 gives strict finite improvements on the trace rectangle at weak nonzero coupling and the same sharp quadratic correction at **both** ends, uniformly in the allowed bulk modulus.

Milton's Problem 13 [1] is the background. Bogdan [2, Proposition 13, pp. 15, 18–19] gives the interval geometry by four support families. His application to polycrystals gives nonemptiness at each $a$ in Hill's interval, which we use. The known simultaneous energy formulation there still has a texture infimum. We give a direct test for the entire tensor, using twelve fields and a local polynomial, without needing the four support values. Kern [3] treats a distinct two-material class.

## 2. A defect with two-sided control

Fix an orthonormal basis $e_1=h,e_2,\ldots,e_6$. Use six compatible strains $E_i$ of means $e_i$ and six symmetric divergence-free stresses $S_i$ of means $T(t)e_i$. All are square integrable. Write $X=(E_i,S_i)_{i=1}^6$ with the sum-of-squares norm, and $Y(t)$ for its means. Define
$$
 w_R(X)=\sum_i(E_i:C_R E_i+S_i:C_R^{-1}S_i-2E_i:S_i),\qquad
 f(X)=\min_{R\in SO(3)}w_R(X).
$$
The same $R$ acts on all loads. Each summand is a squared mismatch, and $0\le w_R(X)\le 2L |X|^2$. As quadratic forms the operator norms are at most $2L$, so on any cell
$$
 |\langle f(X)-f(X')\rangle|
 \le 2L(\|X\|_2+\|X'\|_2)\|X-X'\|_2.                             \tag{3}
$$

For a fixed texture with effective tensor $A$, the least average $w$ at the indicated means is
$$
 d(A,T)=\mathrm{Tr}_V((A-T)A^{-1}(A-T)).
$$
Indeed a compatible zero-mean fluctuation is orthogonal to every solenoidal stress by periodic integration by parts. Thus the cross term is fixed. The minimizing strain for mean $F$ generates a solenoidal stress of mean $AF$ by the cell equation and polarization. For a prescribed stress mean $G$ use $F=A^{-1}G$. Adding a zero-mean solenoidal field to this stress adds just its positive complementary quadratic cost, by the same orthogonality. This proves the complementary identity for measurable bounded coercive coefficients. In particular
$$
 L^{-1}\|A-T\|_{\rm HS}^2\le d(A,T)\le L\|A-T\|_{\rm HS}^2.        \tag{4}
$$
For fixed fields the best texture cost is $\langle f(X)\rangle$. Finite nets of rotations with first-index tie breaking give measurable choices decreasing to it along nested dense nets by dominated convergence. Hence the infimum of $\langle f\rangle$ over admissible fields and $t\in J$, allowing every lattice, is the minimum of $d$ on the compact effective closure times $J$. Denote this number by $d_J$ **only in the proof**. It vanishes exactly when the section meets $J$.

## 3. Universal coefficient table

Set $H=4L$, $B_0=8L^2$. We have $|Y(t)|\le H$. Restrict fluctuations $F=X-Y$ by $\|F\|_2\le B_0$. Indeed the unperturbed trial has cost at most $2LH^2$, while outside the ball the integrated quadratic terms alone exceed $B_0^2/L$ and the integrated cross term is $-2\mathrm{Tr}_V T\ge-12L$. This restriction is harmless uniformly on $J$.

On the unit torus include one representative of every pair $\pm k$ with $0<\|k\|_\infty\le N$, using integer wave vectors. For each strain use the three-dimensional space
$$
 {\cal E}_k=\{\mathrm{sym}(k\otimes v):v\in\mathbb R^3\}
$$
and for each stress its orthogonal complement $\{S:Sk=0\}$. Use orthonormal bases (Gram–Schmidt in fixed coordinate order, omitting zero remainders) times $\sqrt2\cos(2\pi k\cdot z)$ and $\sqrt2\sin(2\pi k\cdot z)$. Each generator occupies one slot of the array. Denote the resulting linear combination by $F_c(z)$, where
$$
 d=36((2N+1)^3-1),\quad c\in\mathbb R^d,\quad
 |c|=\|F_c\|_2\le B_0,\quad |Y+F_c|\le K_N=H+\sqrt{2d}\,B_0 .
$$
The compatible modes are symmetric gradients of periodic displacements.

The best cost of these trials decreases to $d_J$. To see why arbitrary lattices are included, first truncate the fields on their own lattice in $L^2$, using (3). For reciprocal basis matrix $M$, the direction at index $k$ is that of $Mk$. Approximate $M$ by $Q_j/j$ with $Q_j$ nonsingular integer matrices, by rounding $jM$ for large $j$. Put each retained mode at $Q_j k$ on the unit torus. Before changing amplitudes this preserves the joint distribution because $z\mapsto Q_j^T z$ preserves uniform probability on the torus (test the characters). Now project each amplitude into the allowed space at its new direction. The orthogonal projections are continuous away from the zero wave vector, by the constant rank of the displayed maps. They do not increase the coefficient norm. The finitely many changes tend to zero in $L^2$. The cost converges by (3), and all resulting finite lists occur within the stated cutoffs. This argument uses a common frequency map for all slots.
## 4. Polynomial elimination of the orientation

Here and below all averages in the recipe are polynomial coefficient rules. Set
$$
 U_N=2L K_N^2,\qquad p=N^{15},\qquad k_0=N^{25},\qquad
 \epsilon_N=1/(2N^5).
$$
For a unit quaternion $q=(q_0,v)$ use the rotation
$R(q)z=(q_0^2-|v|^2)z+2v(v\cdot z)+2q_0(v\times z)$.
Use $C_R^{-1}=(C^{-1})_R$. Form $z_q=w_{R(q)}(X)/U_N$.
For polynomials let $[\,\cdot\,]_4$ kill monomials with any odd exponent and give $q^{2\alpha}$ the value
$$
 \frac{\prod_i(2\alpha_i-1)!!}{\prod_{s=0}^{|\alpha|-1}(4+2s)} .
$$
Use $(-1)!!=1$ and empty products equal to 1. This is the uniform sphere average in four coordinates, by factoring a standard Gaussian vector into radius and uniform direction. Put
$$
 g_N(X)=\frac{1}{k_0}\sum_{\ell=1}^{k_0}
 \left(\left[\sum_{i=\ell}^{k_0}\binom{k_0}{i}z_q^i(1-z_q)^{k_0-i}\right]_4\right)^p .
                                                                    \tag{5}
$$
This polynomial takes values in $[0,1]$ on $|X|\le K_N$.

**Error.** For interpretation take $p$ independent uniform quaternions. Round each corresponding $z_q\in[0,1]$ by an independent binomial proportion of size $k_0$ with that mean. The averaged minimum of the rounded values is (5), by summing survival probabilities. Replacing all proportions by their means changes that expectation by at most the expected maximum absolute error, at most $\sqrt{p/(4k_0)}=\epsilon_N$ by the sum of second moments.

The unrounded minimum is at least $f/U_N$. To bound its excess, a quaternion within Euclidean distance $\delta=N^{-4}$ of a minimizer changes $z_q$ by at most $4\delta$. Indeed unit quaternion conjugations differ by at most $2\delta$ in operator norm on vectors. The induced actions on symmetric matrices differ by at most $4\delta$, and the two diagonal coefficient operators in the energy change by at most $8L\delta$ each. A cap of this radius has probability at least $\delta^3/100$, by projecting a hemisphere onto the tangent three-ball at its center and using the ball of radius $\delta/2$ in those coordinates (sphere area $2\pi^2$). The probability of missing it is at most $\exp(-N^3/100)$. Thus
$$
 0\le U_N(g_N+\epsilon_N)-f
 \le U_N(2\epsilon_N+4N^{-4}+\exp(-N^3/100)).                       \tag{6}
$$
This tends uniformly to zero on the growing ball since $U_N=O_C(N^3)$.

## 5. A limit test via moments

Finite moments implement a truncated optimization. The orientation minimum and the high-power approximation to the coefficient minimum enter before passage to the limit. This procedure does not separate the sharp endpoints of a general crystal without that limiting minimization.

Take the constant spatial Fourier term
$$
 m_N(c,t)=\mathrm{CT}_z\,g_N(Y(t)+F_c(z)).
$$
Replace sines and cosines by Laurent monomials with their usual coefficients and retain total frequency zero. This is polynomial in $c,t$. Define $\mathcal B$ by killing odd monomials in $c$ and setting
$$
 \mathcal B(c^{2\alpha})=
 B_0^{2|\alpha|}\frac{\prod_i(2\alpha_i-1)!!}
 {\prod_{s=1}^{|\alpha|}(d+2s)} .
$$
This is uniform probability on the $d$-ball, by radial integration. Independently substitute $t=\inf J+u\,|J|$ and use $\mathcal I(u^s)=1/(s+1)$ for $s=0,1,\ldots$. Finally set $q_N=N^9$ and
$$
 W_N(J)=U_N\left(1+\epsilon_N-
 \big\{\mathcal I\mathcal B[(1-m_N)^{q_N}]\big\}^{1/q_N}\right).     \tag{7}
$$
Equations (5) and (7) use the same arrays for every material. All integrations in them have been evaluated by monomial rules.

**Convergence from above, without assuming monotonicity.** The root in (7) is at most the largest $1-m_N$. By (6), $W_N(J)$ bounds the best cutoff cost from above. Conversely take any best cutoff pair $(c_*,t_*)$, which exists by compactness and (3). The homothetic image of the coefficient ball times $J$ with center this pair and ratio $\delta=N^{-4}$ has relative mass at least $\delta^{d+1}$ (also for a singleton). On it
$$
 \|X-X_*\|_2\le(2B_0+\sqrt5 L)\delta .
$$
Thus the true cost rises by at most $4L(H+B_0)(2B_0+\sqrt5 L)\delta$. Add the right side of (6) to bound $U_N(m_N+\epsilon_N)$ there. The root in (7) is at least $\delta^{(d+1)/q_N}$ times the smallest $1-m_N$ there. Consequently the remaining error is at most
$$
 U_N(1-\delta^{(d+1)/q_N})\le U_N(d+1)4\log(N)/q_N=o(1).
$$
Together with Section 3 this proves $W_N(J)\to d_J$ and $W_N(J)\ge d_J\ge0$. Hence (1) is exact. The admissible shears are in the interior of $[0,L/2]$ by coercivity and the strict choice of $L$, so compactness and density of rational thresholds give (2). For an isotropic input every tile has the same stiffness and (4) returns its own shear and bulk.

## 6. Realizing the cuts

There is a deterministic way to extract trial fields from (7). Condition first on $u$, then on successive ball coordinates in the moment of $(1-m_N)^{q_N}$. At each step the conditional mean is a univariate polynomial. For the remaining ball use the same table in its remaining dimension with squared radius $B_0^2-\sum c_i^2$ for coordinates fixed so far. Only even powers of the radius occur. Choose an interior point where this polynomial equals the previous mean. Such a root exists by continuity and positive density throughout the open interval, or use the midpoint for a constant. At the end $U_N(m_N+\epsilon_N)=W_N(J)$, and the true trial cost is at most this number by (6).

For either endpoint choose rational closed brackets containing it of widths tending to zero from (1)–(2). At step $j$ use the first $N$ for that bracket with $W_N<1/j$. The extraction gives a $t$ in the bracket. A finite rotation net with normalized cost error less than $1/(jU_N)$ at each point gives an actual periodic texture by the first-index rule. For instance normalize the nonzero integer four-vectors in a sufficiently large box, using nearest-coordinate rounding after scaling a unit vector and the Lipschitz bound in Section 4. Its effective tensor $A_j$ satisfies
$$
 \|A_j-T(t)\|_{\rm HS}\le\sqrt{2L/j}
$$
by (4) and the trial inequality. This controls all entries at once. The limiting bulk, including either extreme, is exactly the prescribed one. No equality constraint has been imposed prematurely on finite approximants. The bracket choices are specified by real cuts, not by a finite-time test for a zero of an infinite limit.
## 7. Cubic crystals. Exact upper endpoint and strict lower improvement

Let the three eigenvalues in the cubic frame be $a,x,y$ as in Section 1. Uniform hydrostatic strain produces uniform stress, so every texture has the same scalar response $a$. Write $m=\min(a,x,y)$.

### 7.1 Vanishing cumulative loss

For axis $i$, let $p_i$ be the normalized diagonal difference in its perpendicular coordinate plane, and let $s_i$ be the unit off-diagonal shear in that plane. Write $P_v=v\otimes v$ for a rank-one projector. Rotating the cube by $\pi/4$ about $i$ interchanges these modes up to signs and preserves the action on all others. The stiffness jump therefore annihilates every $\mathrm{sym}(e_i^{\rm ax}\otimes w)$, where $e_i^{\rm ax}$ is the corresponding spatial axis. A laminate of the original with fraction $\tau$ of this rotation and normal $i$ has **exactly** the arithmetic stiffness
$$
 A_i=C+\tau(x-y)(P_{s_i}-P_{p_i}).
$$
Constant strain already has continuous traction, so is minimizing. Mix the three resulting tensors equally by any finite sequential lamination. Their arithmetic mean $\bar A$ is cubic with entries
$$
 a,\qquad x'=x-\tau(x-y)/2,\qquad y'=y+\tau(x-y)/3.                 \tag{8}
$$
Indeed the three diagonal difference projectors sum to $3/2$ times the diagonal deviatoric projector. The three shear projectors resolve the off-diagonal space.

If $G$ is the resulting stiffness, then
$$
 (1+4\tau^2(x-y)^2/m^2)^{-1}\bar A\ \le G\le\bar A.              \tag{9}
$$
The upper bound uses uniform strain. For the lower use uniform stress at all mixing nodes, so $G^{-1}\le\sum_i A_i^{-1}/3$. In the exact inverse expansion about $\bar A$ the terms linear in $D_i=A_i-\bar A$ cancel on averaging. The remainder is $\bar A^{-1}D_i A_i^{-1}D_i\bar A^{-1}$. Since $\|D_i\|\le2\tau|x-y|$ and both lower eigenvalue bounds are $m$, this is at most $4\tau^2(x-y)^2\bar A^{-1}/m^2$.

Iterate this *recipe* including rotations of the actual previous output. Finite laminates and rotations preserve the closure by scale separation [2, Proposition 13 and its application]. They preserve matrix order and common positive scaling by the energy principle. Thus one can compare inductively with the **ideal cubic** recurrence (8), multiplying the lower factors in (9), even though intermediate outputs need not be cubic. The ideal entries are convex combinations, $2x+3y$ stays fixed, and the split has multiplier $\rho=1-5\tau/6$. The product of lower factors is bounded below by
$$
 \exp\left(-\frac{4\tau^2(x-y)^2}{m^2(1-\rho^2)}\right).
$$
Take $\tau=1/j$ and $j^2$ steps. The exponent tends to zero and $\rho^{j^2}\to0$. Closedness gives $aP+[(2x+3y)/5]D$. The trace of the uniform-strain bound proves optimality. This verifies the claimed exact upper endpoint. The same small-step argument is used for a composite seed in the companion PC-91062 calculation. Its two phases are not inputs to this problem.

### 7.2 A quantitative obstruction on the compliance side

Let
$$
 s=(2/x+3/y)/5,\quad V_0=2(1/x-s)^2+3(1/y-s)^2,\quad
 M_0=1/m,\quad g=s-1/(2\mu).
$$
Then every isotropic member satisfies
$$
 g\ge0,\qquad 20g^2+25M_0 g\ \ge V_0.                              \tag{10}
$$
Thus if $x\ne y$, even the least shear exceeds the Reuss trace value $1/(2s)$. The positive root gives an explicit improvement.

To see this, the fourth tensor $Q=C_R^{-1}-a^{-1}P-sD$ is completely symmetric and trace-free. In a crystal frame it equals $(1/x-1/y)$ times the tensor $\sum_i(e_i^{\rm ax})^{\otimes 4}-\mathcal S(\delta\delta)/5$, where $\mathcal S$ sums the three pairings. Its squared norm is $V_0$.

For a possibly complex tensor $F$ with these symmetries, let $\mathcal P_n$ project its first symmetric pair to matrices killing a given unit vector $n$. Then
$$
 \|\mathcal P_n F\|^2\ge\|F\|^2/5.
$$
Take $n$ as third axis. Let $S_j$ be the squared norm with $j$ prescribed indices normal and all others tangential. The full norm squared is $S_0+4S_1+6S_2+4S_3+S_4$ and the projected one $S_0+2S_1+S_2$. A plane trace determines the block with two more normal indices up to sign. Thus $S_3\le(4/3) S_1$, because the least-norm symmetric plane cubic with trace $v$ is $(\delta_{ij}v_k+\delta_{ik}v_j+\delta_{jk}v_i)/4$ of squared norm $3|v|^2/4$. If the plane trace of the tangential fourth tensor is $\lambda I_2+B'$ with $B'$ traceless, then $S_2+S_4=6|\lambda|^2+|B'|^2$. Its scalar component $\lambda\mathcal S(\delta\delta)/4$ has squared norm $3|\lambda|^2/2$ and is orthogonal to the remainder. The remainder has squared norm at least $|B'|^2/2$ by Cauchy–Schwarz on the trace. Hence $4S_0\ge S_2+S_4$. These two estimates give the projection bound.

For a texture let $\bar Q$ be its mean. For each unit deviatoric load $e_i$, perturb the constant stress by minus $1/M_0$ times the projection of $Qe_i$ onto mean-zero solenoidal fields. The compliance norm is bounded by $M_0$, so the energy saved is at least the squared projection norm divided by $M_0$. Summing over the five loads gives at least $(V_0-\|\bar Q\|^2)/(5M_0)$ by the Fourier bound and Parseval. The scalar column of $Q$ is zero. Pass to any sequence with isotropic limit and take a subsequential limit $Q_0$ of the means. The total compliance drop tends to $5g$. Also $gI_5+Q_0\ge0$ on deviators by the uniform-stress bound. Since $\mathrm{Tr}\,Q_0=0$, the sum of squares of its shifted eigenvalues is at most $(5g)^2$, giving $\|Q_0\|^2\le20g^2$. This proves (10).
## 8. Finite bounds with nontrivial dependence on bulk

Take in the scalar and deviatoric splitting
$$
 C=\begin{pmatrix} A & u^T\\ u & B I_5\end{pmatrix},\quad
 A,B>0,\qquad U=|u|<\sqrt{AB}.
$$
The bulk eigenvalue $a$ ranges from $A-U^2/B$ to $A$. Define
$$
 D_+=A+2B+2\sqrt2 U,\qquad
 D_-=\begin{cases}A+2B-2\sqrt2 U& U\le \sqrt2 B,\\
 A-U^2/B& U>\sqrt2 B.\end{cases}
$$
For $b=2\mu$ we obtain
$$
 \boxed{\frac{U^2}{5D_++A-a}\le B-b\le\frac{U^2}{5D_-}}.           \tag{11}
$$

Indeed let $u(z)$ be the rotated coupling and $v$ its mean. For a unit deviatoric load $d_0$, the energy lost from the uniform trial is the supremum over compatible fluctuations $e=h\tau+y$, $y$ deviatoric, of
$$
 2\langle\tau u:d_0\rangle-\langle e:C_z e\rangle .
$$
This uses the trial $d_0-e$ and zero mean. For each nonconstant frequency with direction $n$, a compatible mode has squared deviatoric norm at least twice its squared scalar component. The longitudinal lift $\widehat e=\sqrt3\widehat\tau\, n\otimes n$ attains equality and works for any mean-zero $\tau$. Thus the quadratic cost of that lift is at most $D_+\|\tau\|_2^2$. For all fluctuations the cost is at least $D_-\|\tau\|_2^2$, by minimizing $A+Bz^2-2Uz$ over $z=\|y\|_2/\|\tau\|_2\ge\sqrt2$ if the denominator is positive. Both constants are positive.

Optimizing the scalar trial and summing gives, along a subsequence whose effective tensors approach $aP+bD$ and whose means approach $v_0$,
$$
 (U^2-|v_0|^2)/D_+\le 5(B-b)\le (U^2-|v_0|^2)/D_- .
$$
The uniform strain inequality gives $|v_0|^2\le(A-a)(B-b)$ by its two-block positive semidefinite difference. No division by a vanishing bulk gap is needed. This gives (11). In particular for fixed $A,B$ the two true endpoints both satisfy
$$
 2\mu=B-\frac{U^2}{5(A+2B)}+O_{A,B}(U^3)
$$
uniformly in the entire allowed interval. Attainment in the closure at every bulk ensures the coefficient is sharp. For $A=B=1$, $U=\sqrt2/10$, (11) puts **all** $b$ in $[649/650,850/851]$, compared with the trace bounds $[245/246,1]$. These rational enclosures are outer bounds, not claims of exact joint attainability.

## Sources

* [PC-91524, public proposal and numerical benchmark](https://github.com/OpenRSI-Foundation/physics-commons/issues/15288).
* [1] G. W. Milton, [Some open problems in the theory of composites](https://arxiv.org/abs/2008.03394v1), Problem 13.
* [2] P. Bogdan, [On fourteen problems in the theory of composites](https://arxiv.org/abs/2611.29402v3), Proposition 13 and the application to the single-crystal closure. We use the stated preceding bulk and mixing results. The moment inequalities and quantitative constructions here have separate proofs.
* [3] C. Kern, [Limits to the Elastic Moduli of Three-Dimensional Composites](https://arxiv.org/abs/2612.35862v1), introduction and comparison of two-phase bounds.
