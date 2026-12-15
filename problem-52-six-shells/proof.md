# Strict atomic convexity at every electron count through the sixth shell for large nuclear charge

Denis Titov · Independent researcher

## 1. Result and scope

Use Hartree units. For a fixed point nucleus of charge $Z$ let $E_j(Z)$ be the spectral infimum on antisymmetric wave functions of $j$ spin-$1/2$ electrons of

$$
-\tfrac12\sum_i\Delta_i-Z\sum_i|x_i|^{-1}+\sum_{i<h}|x_i-x_h|^{-1},
\qquad E_0(Z)=0.
$$

**Theorem.** For $1\le N\le182$ and real $Z\ge10^{13}$,

$$
D_N(Z)=E_{N-1}(Z)+E_{N+1}(Z)-2E_N(Z)>0 .
$$

More precisely, for all 176 open-shell centres in this range, $\lim_{Z\to\infty} D_N(Z)/Z>1/200$. For the six closed-shell centres the leading order is quadratic. The threshold is a coarse sufficient bound in the nonrelativistic model, far beyond physical nuclear charges. This gives no neutral-lithium sign at $N=Z=3$.

[Our #390](https://github.com/OpenRSI-Foundation/physics-commons/issues/390) treated individual charges, the interior of the second and third shells and the first and last occupations of arbitrary shells. [Bo Chen's #789](https://github.com/OpenRSI-Foundation/physics-commons/issues/789) gives second electron and second hole sequences. Here the new interior counts relative to these sequences are **31–57, 63–107 and 113–179**, or 139 counts. The emphasis is on covering entire shells. The old, smaller charge thresholds still stand where applicable. This is a partial answer to [Problem 52](https://openrsi.foundation/openrsi-physics/#task-frontier-atomic-convexity).

## 2. Controlling the complementary Hilbert space

Dilating gives $Z^2H_0+ZW$ with $H_0$ the sum of unit-charge hydrogen Hamiltonians and $W$ the electron repulsion. Write $C_n=2\sum_{i=1}^n i^2$ with $C_0=0$. For $j=C_{n-1}+k$, $1\le k\le2n^2$, write

$$
\sigma_j=n-1+\frac{k}{2n^2},\qquad
g_n=\frac1{2n^2}-\frac1{2(n+1)^2}.
$$

The free ground space $P$ has all shells below $n$ filled and arbitrary $k$ electrons in shell $n$. Its energy is $-\sigma_j$. On the orthogonal complement the free energy is at least $-\sigma_j+g_n$ by the one-particle spectrum, including its continuous part. Use $p_j$ for the least eigenvalue of $PWP$ on this entire ground space.

For a unit vector $\psi$ there the kinetic expectation is $\sigma_j$, by the hydrogen virial identity or dilation of the free eigenfunction. Hardy in the relative coordinate gives $\langle |x_i-x_h|^{-2}\rangle \le \|(\nabla_i-\nabla_h)\psi\|^2$. Summing and using Cauchy–Schwarz,

$$
\|W\psi\|^2\le2j\binom j2\sigma_j
\le2\cdot183\binom{183}2\cdot7=42664986<6550^2 .
$$

In particular $0\le p_j\le6600$. For any unit form vector with projected norms $u,v$ on $P,P^\perp$, discard only the nonnegative complementary repulsion. The energy above $-\sigma_j Z^2$ is at least

$$
Z p_j u^2+Z^2 g_n v^2-2 Z\cdot6550\,uv
\ \ge\ Zp_j-500\cdot6550^2,
$$

since $g_n-p_j/Z\ge15/6272-6600/10^{13}>1/500$ for $j\le183$. The opposite bound $Zp_j$ uses a ground-space trial. Consequently for $0\le j\le183$, with $\sigma_0=p_0=0$,

$$
-\sigma_jZ^2+p_j Z-21500000000\le E_j(Z)\le-\sigma_jZ^2+p_jZ. \tag{1}
$$

At $N=C_n$ use the free lower bounds on both sides to get $D_N\ge g_n Z^2-13200 Z>0$. At any other centre the free second difference vanishes. Once $p_{N-1}+p_{N+1}-2p_N>1/200$ holds, (1) gives $D_N>Z/200-43000000000>0$. These estimates use the full-space argument of #390. [Energy.lean](Energy.lean) checks the scalar completion and the last sign implications. The operator statements are written arguments.

## 3. Compressing a shell

Hereafter use one fixed $n\le6$ with $d=2n^2$. In shell $n$ index spin orbitals $i$ by $(l,m,t)$ with $0\le l<n$, $-l\le m\le l$, $t=\pm1$ twice the spin projection. Order by $l$, then $m$, then spin up first. Put $p_{C_{n-1}+k}=w_{\rm core}+e_k$ for $0\le k\le d$. In this equation $w_{\rm core}$ is the exact expectation of repulsion in the completely filled lower shells. It cancels from the relevant second differences.

On the degenerate free space $e_k$ is the minimum expectation of the following valence operator. The one-body term is diagonal with entries
$A_l=\sum_{a\ {\rm core}}\langle ia\Vert ia\rangle$.
Here $\langle ij\Vert uv\rangle$ is the direct Coulomb integral minus exchange in normalized orbitals. The two-body term has pair matrix $V_{ij,uv}=\langle ij\Vert uv\rangle$ on $i<j,u<v$. This follows by contracting the filled core in the Slater basis. Separate orbital and spin rotation invariance gives the one-body diagonality since each $l$ occurs once with spin $1/2$. No spin or orbital sector is removed. In particular the lower bounds apply to entangled superpositions of determinants.

The trial upper bound $U_k$ uses the determinant of the first $k$ spin orbitals ordered by **increasing** $l$, **decreasing** $t$, **decreasing** $m$. Its energy is the sum of the selected $A_l$ and all selected diagonal unordered pair entries. This trial does not need to minimize the energy.

## 4. Necessary moment conditions for a lower bound

Average the state over separate orbital and spin rotations and inversion. This preserves its energy. All needed matrices may be made real by taking the real part in the indicated basis, because the energy and all coefficients are real. The coupling coefficients below are real in this convention. Write the one-body occupations as $f_l\in[0,1]$. Set

$$
P_{ij,uv}=\langle c_i^\dagger c_j^\dagger c_v c_u\rangle
$$

for the valence annihilators $c_i$. In the remaining sections $P$ denotes this pair matrix, with antisymmetric extension in each pair and zero on repeated indices within a pair.

Couple the two orbital momenta to $J$ and the spins to $S\in\{0,1\}$. Use sectors $\lambda=(J,S,(l+h)\bmod2)$ with multiplicity labels $(l,h)$ for $l\le h$, $|l-h|\le J\le l+h$, retaining $J+S$ even at $l=h$. Each sector contains $d_\lambda=(2J+1)(2S+1)$ magnetic copies. In this coupled basis the invariant matrix is a direct sum of $I_{d_\lambda}\otimes X_\lambda$ by Schur's lemma. Parity here just separates opposite inversion eigenvalues.

For clarity, the ordered determinant coefficient for a label $(l,h)$ is the orbital Clebsch–Gordan coefficient times the spin coefficient, times $\sqrt2$ at $l=h$, with the phase convention below. Magnetic projections are the sums of the individual projections. The factor $\sqrt2$ accounts for antisymmetrizing within equal subshells on passing to ordered pairs. For $l<h$ the orbital labels already determine the order. The matrices $V_\lambda$ result by transforming $V$ on the copy with both projections zero. They determine the energy

$$
c(x)=\sum_l d_l A_l f_l+\sum_\lambda d_\lambda
 \operatorname{Tr}(V_\lambda X_\lambda),\qquad d_l=2(2l+1), \tag{2}
$$

where $x$ collects the $f_l$ and the independent real matrix entries.

Use these equalities, with $m_l(u,v)$ the number of appearances of $l$ among the two subshell labels,

$$
\sum_l d_l f_l=k,\qquad
\sum_{\lambda,(u,v)}d_\lambda m_l(u,v)(X_\lambda)_{uv,uv}=(k-1)d_l f_l. \tag{3}
$$

The second is contraction over the other particle, summed over the subshell. The three sets of positive matrices used here are

* $X_\lambda$ itself, as a Gram matrix of pair annihilations.
* $X_\lambda+\operatorname{diag}(1-f_l-f_h)$, from pair creation using the anticommutation relations and one-body diagonality.
* Compressions of the positive matrix of one-body products
$$
G_{ij,uv}=\langle(c_i^\dagger c_j)^\dagger c_u^\dagger c_v\rangle
=\delta_{iu}\delta_{jv} f_{l_j}-P_{ju,vi}. \tag{4}
$$

The last tests use ordered subshell labels and zero magnetic differences. Their real coefficient lists are explicit in the verifier. Any lists would give necessary inequalities by compression. No sufficiency of these conditions for representability is assumed. These are versions of the standard two-particle $P,Q,G$ conditions.

Finally, all entries of $X_\lambda$ have absolute value at most $\min(\binom k2,4n-2)$. For the first bound use positivity and the total pair trace. For the second use the copy with both projections zero. A normalized coupled annihilator there has at most $2(2n-1)$ coefficients, since the first magnetic index and spin determine the second. Each elementary double annihilator has norm at most one. Cauchy–Schwarz bounds the squared norm by the support count. Apply Gram Cauchy–Schwarz to off-diagonal entries. This support estimate is important for certifying some almost filled shells.

## 5. Verifying integer witnesses

Write (3) with zero right-hand sides after subtraction, as $E(x)=0$, and write the positive blocks as $F_b(x)\succeq0$. Each witness gives an equality multiplier $y$ and lower triangular matrices $L_b$, all stored as integers divided by $10^{12}$. For every feasible $x$,

$$
c(x)\ge c(x)+y^\top E(x)-\sum_b \operatorname{Tr}(L_b L_b^\top F_b(x))
=r_0+\sum_i r_i x_i. \tag{5}
$$

We use an enclosure for the expression on the right. Subtract from the lower endpoint for the constant the sum of the maximum absolute residual coefficients times the variable bounds from Section 4. This gives $L_k^{\rm low}\le e_k$. In particular no exact feasibility of a floating solution is required. Any real equality multipliers and any triangular factors work in (5).

The ordering in each row of the factors file is first the $n$ contractions, then particle count, then lower triangles in row order. For each coupled sector come the pair and hole blocks, followed after all those sectors by the blocks from (4). The sector order is first appearance in loops over $l,h,J,S$ as in [check.py](check.py). Each off-diagonal in a symmetric matrix inner product has weight two. There is one row per $k=0,\ldots,d$. [propose.py](propose.py) describes a numerical search. Verification uses the supplied witnesses and no numerical solver.

**Matrix elements.** The default verification [alternate.py](alternate.py) obtains the angular factors by coupling spherical harmonics. With $C_{kq}=\sqrt{4\pi/(2k+1)}Y_{kq}$ one has
$$
\langle h,p|C_{kq}|l,m\rangle=
\sqrt{(2l+1)/(2h+1)}\,
\langle l0,k0|h0\rangle\langle lm,kq|hp\rangle ,
$$
where $p=m+q$. In $\langle ab|V|ij\rangle$ the two factors are the conjugate $a\to i$ element and the $j\to b$ element. Include the negative-index phases and the unnormalized angular norms on each side. The product is rational as tested by squaring. The radial Laguerre polynomial is generated by successive coefficient ratios with constant term one, absorbing its positive normalization. In the outer triangle put $r=s+t$. The corresponding formula for the integral below is then
$\sum_{j=0}^u\binom uj j!(u+v-j)!/[a^{j+1}(a+b)^{u+v-j+1}]$.

For a separate comparison, [integrals.py](integrals.py) uses the unnormalized functions
$r^l L_{n-l-1}^{2l+1}(2r/n)e^{-r/n} P_l^{|m|}(\cos\theta)e^{im\phi}/\sqrt{4\pi}$, with the Condon–Shortley sign in the associated Legendre function. Normalization uses exact squared norms. The addition theorem expands the interaction in $r_<^j/r_>^{j+1}$ times the angular Legendre kernel. Products of associated Legendre functions are expanded by matching polynomial coefficients after removal of $(1-x^2)^{|m-m'|/2}$. Each angular product uses norm $(j+|M|)!/[(2j+1)(j-|M|)!]$ and the addition theorem supplies the further factor $1/(2j+1)$. The two radial triangles reduce to

$$
\int_0^\infty e^{-ar}r^u\int_0^r e^{-bs}s^v\,ds\,dr
=\frac{u!v!}{a^{u+1}b^{v+1}}-
\sum_{i=0}^v\frac{v!(u+i)!}{i!\,b^{v+1-i}(a+b)^{u+i+1}}.
$$

All radial powers here are nonnegative by the angular selection rules. The determinant integrals are rational before normalization. This separate comparison and the numerical search adapt the hydrogenic integral routines in [#390](https://github.com/DTitovAI/physics-commons-research/blob/29c23e0df204732a569173f9e2bcbe7527577d98/problem-52-open-shells/hydrogen_shell.py).

**Phases.** Relative to the conventional spherical harmonics, negative $m$ in this orbital convention carries a factor $(-1)^m$. Apply one such factor per negative index in the standard real Clebsch–Gordan factorial formula. Opposite spins have coefficient $1/\sqrt2$ in the triplet, $t_{\rm first}/\sqrt2$ in the singlet. Equal spins have coefficient one only in the triplet. [angular.py](angular.py) checks orbital lowering, normalization and exchange identities with exact ratios of radicals for every $l,h\le5$. It checks the coupled dimension and compares the filled-shell trace to a direct determinant evaluation. For (4) one can simply take the indicated coefficients of [check.py](check.py) as definitions of test vectors.

**Arithmetic.** Every normalized two-body entry and each coupled coefficient is a signed square root of a rational. Integer square root gives a centre at scale $B=10^{24}$ with at most one grid unit of error. Zeros skipped in the coupling loops have exact zero squared coefficient, as checked in the code. Products of $q\le4$ such centres $z_i$ have integer radius at most
$B^{4-q}(\prod_i(|z_i|+1)-\prod_i|z_i|)$
at common scale $B^4$. Integral weights multiply the centres with sign and the radii in absolute value. One-body costs are enclosed directly by rational flooring. The final scale in (5) is $B^4\,10^{24}$, including both factors of the dual grid. All subsequent operations in the verifier use unbounded integers or fractions.

## 6. Outcome

The exact checks give the following minima of $L_{k-1}^{\rm low}+L_{k+1}^{\rm low}-2U_k$ rounded downward to millionths. The last column refers to the **valence** count in that shell.

| Shell | Independent coordinates | Certified lower bound | Minimizing $k$ in this test |
|---|---:|---:|---:|
| 1 | 2 | 0.624999 | 1 |
| 2 | 9 | 0.138663 | 1 |
| 3 | 31 | 0.046968 | 7 |
| 4 | 88 | 0.022000 | 12 |
| 5 | 215 | 0.011965 | 14 |
| 6 | 467 | 0.006718 | 23 |

[Recomputed angular-coupling route](alternate.txt) · [Polynomial route](checks.txt) · [Angular checks](angular.txt)

In each case the lower endpoint exceeds $1/200$. Equation (1) now proves the theorem. For the largest shell the full determinant dimension at half filling is $\binom{72}{36}$, while the lower certificate has 467 independent moment coordinates. Extending this conclusion to all shells would require uniform estimates. Extending it toward physical charges also requires much sharper control of the complement. Neither follows from these six finite certificates.
