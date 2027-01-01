# How close is the equally phased optical ket to losing an orbit dimension?

## 1. Statement

Consider [PC-91583](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91583), with the [original ordering](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755). In $m$ modes take one copy of each Fock ket of total occupation at most two, in increasing lexicographic order with the first coordinate compared first. Give term $j$, starting at 1, amplitude $\exp(2\pi i j/J)/\sqrt J$, $J=(m+1)(m+2)/2$. Call this unit ket $\psi_m$.

The answer is **yes**. The orbit dimension including phase is $2m^2+3m+1$ for every $m\ge1$. This qualitative answer is due to [Qingyun Qian, #15843](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843). We quantify its stability.

Let $\mathcal D_m$ consist of unit kets of cutoff **at most two** admitting a nonzero infinitesimal Hermitian Gaussian stabilizer, with the operator acting on the **full** Fock space. For a unit input of that cutoff put
$$
 r(\psi)=\min_{\phi\in\mathcal D_m}\sqrt{1-|\langle\psi,\phi\rangle|^2}.
$$
This is the minimum trace distance to a pure state of smaller orbit dimension. It is also the least norm of a possibly unnormalized additive error producing that loss of rank, allowing the zero vector. In particular the error may change the vacuum amplitude and any individual pair amplitude.

**Theorem.** The finite minimum in §2 gives $r$ for arbitrary such kets. For the prescribed ramp there exist absolute positive constants $c_*,C_*$ such that
$$
  c_* J^{-5/2}\ \le\ r(\psi_m)\ \le\ C_* J^{-5/2}.
  \tag{1}
$$
Thus the preparation radius has order $m^{-5}$. The least infidelity has order $m^{-10}$. This is a statement about proximity to a continuous symmetry. A lone reflection does not entail loss of dimension.

[Mamon, Appendix J](https://arxiv.org/pdf/2506.07995v5#page=46) posed the phase example. [Soga, #15887](https://github.com/OpenRSI-Foundation/physics-commons/issues/15887) and [Polikarpova, #15944](https://github.com/OpenRSI-Foundation/physics-commons/issues/15944) analyze symmetries for structured phase or weight changes, including a cyclic determinant formula in the latter work. We use the passive reduction and phase structure in these works. The new part is the distance problem for unrestricted errors within the cutoff and its matching power bounds. In particular no structured ansatz is imposed on a nearest rank-deficient ket.

## 2. An exact finite formula

Write the ket in Bargmann notation as
$$
 P(x)=v+a^T x+\tfrac12 x^T M x,\qquad M^T=M.
$$
Its squared norm is $|v|^2+\|a\|^2+\tfrac12\|M\|_F^2$. Vary over orthonormal mode bases, so the last two coefficients transform as $U^\dagger a,U^\dagger M\bar U$. In each basis apply the following three masks. A deletion costs the squared norm of the deleted coefficients in this formula, including both copies of each off-diagonal matrix entry. **The smallest cost is $r^2$.**

1. Delete the first linear entry and all quadratic entries meeting the first mode.
2. If $m\ge2$, delete the first two linear entries and all quadratic entries meeting the first two modes **except** $(1,2),(2,1)$.
3. Partition the modes into three possibly empty groups $E,F,G$. Delete the vacuum. Keep only the linear entries in $E$ and the quadratic entries in $E\times F,F\times E,G\times G$.

Indeed in the question's generator the product of the highest nonzero part of $P$ with the degree-two creation polynomial must vanish. This kills $B$ by the integral domain property. Next the degree-one creation term gives $u=0$, also for a constant ket. Thus in a diagonal basis of the passive Hermitian matrix $A$, with eigenvalues $l_i$, the equations are
$$
 cv=0,\quad(c+l_i)a_i=0,\quad(c+l_i+l_j)M_{ij}=0 .
$$
For $c\ne0$, take $E,F$ at eigenvalues $-c,0$ respectively and put the rest in $G$. The whole third mask is allowed by assigning eigenvalues $-1,0,-1/2$ with $c=1$.

For $c=0$, some nonzero charge $l$ occurs. Its sector has no linear term and can couple only to $-l$. If that block is zero the first mask works. Otherwise use independent unitary changes on the two sectors to take a singular value decomposition of the rectangular block (conjugate the right basis as needed). One nonzero singular pair is isolated and gives mask 2. Conversely take the generator with one charge 1 or a pair $1,-1$, all others zero, for masks 1 and 2. These masks describe a compactly parameterized union of linear spaces. Orthogonal projection onto a space maximizes overlap after normalization, proving the formula, including the assertion for unnormalized errors.

Here is a useful necessary test with a nonzero vacuum. A deficient ket has a unit vector $w$ and $\sigma\ge0$ with
$$
 M\bar w=\sigma w,\qquad a^\dagger w=0 .
 \tag{2}
$$
Use the deleted mode in mask 1 or a normalized, suitably phased sum of the pair in mask 2. We only need necessity.

## 3. The prescribed state and a tridiagonal inverse

Temporarily multiply the ket by $\sqrt J$ and remove its common phase. Reverse the mode labels after doing the lexicographic ordering. The linear index relative to the vacuum is $t_j=j(j+1)/2$. The pair index for $i\le j$ is $t_j+i$, by counting preceding words, including the equal pair. Put $\zeta=e^{2\pi i/J}$. Rephase variable $j$ first by $\zeta^{-t_j}$ and then by $e^{i\theta_j}$, with $\theta_j=\pi j(j-1)/(2J)$. This gives
$$
 v=1,\quad a_j=e^{i\theta_j},\quad
 M=dI+B,\quad d=\sqrt2-1,\quad B_{ij}=e^{i|\theta_i-\theta_j|}.
$$
In particular $a=B e_1$. The $\sqrt2$ on the diagonal comes from the Fock normalization.

For $m\ge2$ put $h_j=\theta_{j+1}-\theta_j=\pi j/J$, $1\le j<m$. Write $E$ now for the diagonal projection onto the two endpoints. Then
$$
 B^{-1}=K=\tfrac12 E+iH,\qquad
 H=\tfrac12\sum_{j<m}
 \begin{pmatrix}\cot h_j&-\csc h_j\\-\csc h_j&\cot h_j\end{pmatrix}_{j,j+1}.
 \tag{3}
$$
Multiplying a row against any column verifies this using the two consecutive phase ratios $e^{\pm i h_j}$. Consequently
$$
 M^\dagger M=d^2 I+B^\dagger(I+dE)B.
 \tag{4}
$$
The smallest singular value of $M$ is at least $d+c/J^2$ for an absolute $c>0$, since $\|K\|\le C J$ by (3). Below $c,C$ denote positive constants that may change between inequalities.

For an exact vector (2) set $y=B\bar w$. Its first entry vanishes. Since $\sigma>d$,
$$
 \Re\bar w=\Re y/(\sigma-d),\qquad \Im\bar w=-\Im y/(\sigma+d).
$$
The first row of $K y=\bar w$ forces $y_2=0$, and iterating forces $y=0$. For $m=1$ use $a_1=1$. This proves the stated answer and strict positivity of the distance for every finite $m$. The rank is the real parameter count in the question, since the infinitesimal action is injective.

## 4. Near-coincidence of several singular values gives the upper bound

For $m\ge5$ take vectors supported in the first five modes with $\sum_{j=1}^5 e^{-i\theta_j}x_j=0$. This is a four-dimensional complex space. All rows of $Bx$ from row 5 on vanish. On the first four, subtract the same vanishing sum multiplied by $e^{i\theta_i}$. The coefficient differences are $O(J^{-1})$, so $\|Bx\|\le C J^{-1}\|x\|$. By (4) and min-max, the four smallest singular values of $M$ lie in $[d,d+C/J^2]$.

In unitary congruence coordinates diagonalizing the complex symmetric $M$ with nonnegative diagonal, change these four entries to $d$. Such coordinates follow also by diagonalizing the real self-adjoint map $w\mapsto M\bar w$ and pairing opposite eigenvalues via multiplication by $i$. Real rotations of this four-space fixing the real and imaginary parts of the transformed $a$ contain a one-parameter subgroup. Hence the changed ket loses rank at cost $O(J^{-2})$ in unnormalized norm. Divide by $\sqrt J$ for (1).

## 5. A boundary estimate for approximate singular vectors

We give details because a determinant test for nonzero rank can lose many powers with growing dimension. It suffices to rule out an unbounded sequence of $m$ with a unit $w$ and $\sigma\ge0$ such that
$$
 |a^\dagger w|\le\epsilon,\qquad
 \|f\|\le\epsilon,\quad f=\sigma w-M\bar w,\qquad
 \epsilon=o(J^{-2}).
 \tag{5}
$$
Indeed, a smaller-order perturbation in (1) would leave the unnormalized vacuum nonzero and yield (5) from (2), with a fixed factor for the Frobenius norm.

By (4), $\sigma-d\ge c/J^2$ and $\sigma\le Cm$. Define
$$
 \alpha=(\sigma-d)^{-1},\quad\beta=(\sigma+d)^{-1},
 \quad k=\sqrt{\alpha\beta},\quad \eta=\sqrt\alpha\,\epsilon .
$$
In particular $c/m\le k\le CJ$, $\sigma k=\sqrt{1+d^2 k^2}$ and $\alpha=k(\sigma k+dk)$ is comparable to $k(1+k)$.

Write $y=B\bar w$, $X=\sqrt\alpha\,\Re y$, $Y=\sqrt\beta\,\Im y$, $R=(X-Y)/\sqrt2$, $S=(X+Y)/\sqrt2$, and $Z=\|(R,S)\|$. Then
$$
 |R_1|+|S_1|\le 2\eta,\qquad Z\ge\alpha^{-1/2}-\eta\ge \tfrac12\alpha^{-1/2}.
 \tag{6}
$$
In fact $y_1=\overline{a^\dagger w}$ and the real and imaginary parts of $\bar w$ are $\alpha\,\Re(y+f)$ and $-\beta\,\Im(y+f)$. This also proves the norm bound as $\alpha\epsilon=o(1)$.

Substitution in (3) gives two real equations
$$
 H R=kR+\tfrac12 E b+F,\qquad H S=-kS+\tfrac12 E b'+G,
 \tag{7}
$$
$$
 b=dk R-\sigma k S,\qquad b'=\sigma k R-dk S,
 \qquad \|F\|+\|G\|\le 2k\eta .
$$
For example $H X=-\sqrt{\alpha/\beta}\,E Y/2-k(Y+\sqrt\beta\,\Im f)$ and $H Y=\sqrt{\beta/\alpha}\,E X/2-k(X+\sqrt\alpha\,\Re f)$. Only the endpoint entries of $b,b'$ will be used.

### 5.1. Link variables and the long wavelength case

For the first equation introduce a slope on each side of a site. Set
$$
 v_1^-=-b_1,\quad v_m^+=b_m,\quad
 v_j^+=\frac{R_{j+1}-\cos(h_j)R_j}{\sin(h_j)},\quad
 v_{j+1}^-=\frac{\cos(h_j)R_{j+1}-R_j}{\sin(h_j)}
 \quad(1\le j<m)
$$
where the last two formulas use the indicated links. Equation (7) says $v_j^-=v_j^++2k R_j+2F_j$. Across each link $(R_j,v_j^+)$ evolves by the orthogonal matrix with first row $(\cos h_j,\sin h_j)$ and second row $(-\sin h_j,\cos h_j)$. The second equation has the same description with $S,-k,b',G$.

Take a sufficiently large absolute $A_0$ to be fixed below. If $k\le A_0/m$, the two initial values and incoming slopes are $O_{A_0}(\eta)$. At each jump the norm increases by at most a factor $1+2k$ plus additive error $2(|F_j|+|G_j|)$. The total additive error before amplification is $O(\sqrt m\,k\eta)$. Thus $Z\le C_{A_0}\sqrt m\,\eta$, contradicting (6) since $\sqrt m\,\alpha\epsilon=o(1)$ in this case.

### 5.2. The far endpoint

Now $k\ge A_0/m$. The link summands of $H$ have lesser eigenvalue $-\tfrac12\tan(h_j/2)$, so $H\ge-C I/m$. Take $A_0$ large enough that $H+k I\ge kI/2$. Eliminate the last $S$ coordinate by writing
$$
 L=H+kI+\tfrac{dk}{2} e_m e_m^T,\qquad
 S=L^{-1}\big(\tfrac{\sigma k}{2} R_m e_m+\tfrac12 b'_1 e_1+G\big).
$$
We have $\|L^{-1}\|\le2/k$ and $(L^{-1})_{mm}\le2/((1+d)k)$ by comparison to the inverse of $k(I+d e_m e_m^T)/2$. Thus
$$
 \|S\|\le C(1+1/k)(|R_m|+\eta),\qquad
 b_m=D R_m+e,\quad
 k(d-\sigma^2/(1+d))\le D\le dk,\quad
 |e|\le C(1+k)^2\eta/k .
 \tag{8}
$$
For $k\ge K_0$ with $K_0$ a large fixed constant, $D\ge0$, since $\sigma^2=d^2+k^{-2}$. For $k\le K_0$ we have $D\ge-C/k$. Since $\cot h_{m-1}\ge c m$ for large $m$, increasing $A_0$ if necessary ensures
$$
 D+\cot h_{m-1}\ge\tfrac12\cot h_{m-1}
 \tag{9}
$$
in both cases. All constants here are independent of $m$.

### 5.3. Decreasing phase weights

Use $c_j=\cot h_j$. The identity on a link is
$$
 (v_j^++k R_j)^2+(1+2k c_j-k^2)R_j^2
 =
 (v_{j+1}^--kR_{j+1})^2+(1+2k c_j-k^2)R_{j+1}^2 .
 \tag{10}
$$
It follows by expansion using the two slope formulas. At a site the two middle slopes $v_j^--kR_j$ and $v_j^++kR_j$ differ by $2F_j$. Summing (10) therefore gives, with $B_i(c)=b_i^2+R_i^2+2k b_iR_i+2k c R_i^2$,
$$
 B_m(c_{m-1}) +2k\sum_{j=2}^{m-1}(c_{j-1}-c_j)R_j^2
 = B_1(c_1)+\mathcal E,\qquad
 |\mathcal E|\le C kJ\eta(\|R\|+\eta).
 \tag{11}
$$
Indeed, replacing the left slope at site 1 and the right slope at site $m$ uses the same two-unit forcing relation as at interior sites. The sum of differences of squares is bounded by $2\|F\|$ times the sum of the two slope-vector norms after the $\pm kR$ adjustments. Those norms are $O(J\|R\|+(1+k)\eta)$ by the link formulas, (6), (8), $k\le CJ$ and $1/k=O(m)$.

Set $W=J\sum_{j=1}^m R_j^2/j^2$. We have $c_{j-1}-c_j\ge c J/j^2$ by integrating $\csc^2$ and $\sin x\le x$. The left endpoint costs at most $CkJ\eta^2$ since $(1+k)^2\le CkJ$. By (8)–(9),
$$
 B_m(c_{m-1})\ge k c_{m-1}R_m^2-C(1+k)^2\eta |R_m|.
$$
Using (6) for the missing first weight gives
$$
 \|R\|^2\le C W,\qquad W\le C J\eta(\eta+\|R\|).
 \tag{12}
$$

### 5.4. Closing the estimate

If $k\le K_0$, (12) gives $\|R\|\le C J\eta$ and (8) yields $Z\le C J\eta/k$. By (6) this implies $\epsilon\ge c k/(J\alpha)\ge c'/J$, impossible.

If $k\ge K_0$, take the scalar product of the first equation of (7) with $R$. By (6), (8) and $D\ge0$,
$$
 k\|R\|^2\le\|R\|\|H R\|+C k\eta(\eta+\|R\|).
$$
When $\|R\|\le C'\eta$ for a sufficiently large constant, (8) and (6) already give $\epsilon\ge c/\alpha\ge c'/J^2$. Otherwise absorb the error and obtain $k\|R\|\le 2\|H R\|$. From (3) each entry of column $j$ is bounded by $CJ/j$, with at most three entries per row and column. Hence $\|H R\|^2\le C J W$. Substituting (12) gives
$$
 Z\le C\|R\|\le C J^2\eta/k^2,\qquad
 \epsilon\ge c k^2/(J^2\alpha)\ge c'/J^2.
$$
This contradicts (5) in the last regime. The positive finite-mode distances absorb the finitely many small $m$. This proves (1).

## 6. Scope

The exponent is sharp up to multiplicative constants. We do not identify the asymptotic constant or all closest kets. The estimate controls state preparation within the cutoff. It does not bound the smallest Fisher eigenvalue for a specified choice of generator units. The numerical checks test the reduction, a singular-value construction and both boundary signs. The proof is analytic.
