# How many modes suffice for Gaussian entanglement of purification?

## 1. Statement

Fix a finite-energy bosonic Gaussian marginal $\rho_{AB}$ on $N_A+N_B$ modes. Write $F_{a,b}$ for the infimum of the entropy of $AA'$ over pure Gaussian extensions on $AA'BB'$ with $a$ modes at $A'$ and $b$ at $B'$. Empty feasible sets have value $+\infty$. All mode counts are finite integers. Then

$$
\inf_{a,b} F_{a,b}=F_{N_A,N_B},
$$

and the right side is a minimum at a finite covariance. More precisely, given **any** feasible total budget $s$ of auxiliary modes, there is a minimizer among $a+b\le s$ satisfying $a\le N_A$ and $b\le N_B$.

This is the bosonic minimum-purification question, Conjecture 2 of [Windt, Jahn, Eisert and Hackl, §6.1](https://scipost.org/10.21468/SciPostPhys.10.3.066). Section 5 gives a finite fermionic version. This argument is entirely within Gaussian purifications. It leaves Conjecture 1 about unrestricted purifications open.

## 2. Existence under a finite budget

Use vacuum covariance $I$, canonical commutators $[R_j,R_k]=2i\Omega_{jk}$ with $\Omega$ the direct sum of the usual two-dimensional skew blocks, and natural logarithms. A change of log base just rescales the cost. We use the Williamson and thermal decompositions as in [Weedbrook et al., Eqs. (44)–(49)](https://arxiv.org/abs/1110.3234). A Gaussian state with symplectic eigenvalues $2t_i+1$ has entropy $\sum_i g(t_i)$, where

$$
g(t)=(1+t)\log(1+t)-t\log t,\qquad g(0)=0.
$$

This function is continuous, strictly increasing and unbounded on $[0,\infty)$. Displacements on the physical systems can be undone and restored locally. Displacements of auxiliary systems can be set to zero. We work with zero means. A feasible purification with $N_A+N_B$ auxiliary modes exists by purifying each thermal normal mode with a two-mode squeezed state, using two vacua for a vacuum input, then restoring the physical Gaussian transformation. The auxiliary labels can be assigned arbitrarily. The transformation on the physical system in this existence construction reproduces the prescribed marginal.

Fix a feasible split and a minimizing sequence with $S(AA')\le C<\infty$. By purity and subadditivity,

$$
S(A')=S(ABB')\le S(A)+C,\qquad S(B')\le S(B)+C .
$$

Normalize the covariances of $A'$ and $B'$ separately to Williamson diagonal form by local auxiliary Gaussian unitaries. They preserve the physical marginal and cost. Hence each of the normalized auxiliary diagonal entries on side $X$ is at most $1+2g^{-1}(S(X)+C)$ for $X=A,B$. The physical diagonal is fixed. Positivity bounds every cross entry by the geometric mean of the corresponding diagonal entries.

This bounded sequence in finite dimension has a convergent subsequence. Physicality $V+i\Omega\succeq0$, purity $V\Omega V=\Omega$ and the prescribed physical block are closed conditions. In particular the limiting covariance is nonsingular by purity. The cost is continuous, including at pure modes, by the eigenvalues of $iV_{AA'}^{1/2}\Omega_{AA'}V_{AA'}^{1/2}$ and continuity of $g$. Thus each feasible split has a minimum. There are only finitely many splits in the budget.

## 3. A mode inside the auxiliary subsystem

Take any pure extension with $a>N_A$. Work for now only on its left marginal $C=AA'$, with $m=N_A+a$. Choose canonical coordinates $R$ in which this marginal is a product of thermal states with occupations $t_1\ge\cdots\ge t_m\ge0$. This is a basis for analyzing the state. We keep track of the **original** physical and auxiliary subspaces in this basis.

Represent quadratures by real coefficient vectors $x$ through $x^T R$. Let $W\subset\mathbb R^{2m}$ be the subspace of coefficients of the original $A'$ observables. It has dimension $2a$, is symplectic, and the original $A$ spans its symplectic complement. In the chosen coordinates put $J=-\Omega$. Then $J^2=-I$, $J^TJ=I$, and

$$
\dim_{\mathbb R}(W\cap JW)\ \ge\ 4a-2m=2(a-N_A)>0 .
$$

This intersection is $J$-invariant. For a unit vector $x$ in it the pair $x,Jx$ lies in $W$, is orthonormal and satisfies $x^T\Omega Jx=1$. Its plane $U$ describes one mode $u$ with two simultaneous properties.

* It is an auxiliary mode. Extend this canonical pair to a symplectic basis **of $W$**. Isolating $u$ requires only a change of modes on $A'$, leaving $A$ untouched.
* It is passive in the thermal coordinates. An orthonormal canonical completion in the whole of $C$ exists by extending one complex unit vector to a unitary basis. Since $JU=U$, the symplectic and Euclidean complements of $U$ coincide. The original $A$ together with the remaining $A'$ modes spans exactly this complement. Its entropy can therefore be computed in that passive completion. Different canonical bases of the complement are related by a Gaussian unitary within the complement.

In particular, the passive completion need not respect the split between $A$ and the remaining auxiliary modes. It is used only to compute an entropy after isolating $u$.

## 4. The entropy comparison and the budget argument

In the thermal coordinates the annihilation operators $c_i$ satisfy $\langle c_i c_j\rangle=0$ and the occupation matrix $K_{ij}=\langle c_j^\dagger c_i\rangle$ is $\operatorname{diag}(t_1,\ldots,t_m)$. A passive change $c\mapsto Qc$ takes $K$ to $QKQ^*$ and preserves the vanishing anomalous moments. Choose the first mode to be $u$. The remaining subsystem has occupation matrix the principal compression $K_0$ deleting row and column one. A passive diagonalization of $K_0$ puts this centered Gaussian marginal into product thermal form.

Write $\mu_1\ge\cdots\ge\mu_{m-1}$ for its eigenvalues. By the min-max principle on the codimension-one subspace, $t_j\ge\mu_j\ge t_{j+1}$. Thus

$$
S(C)-S(C\setminus u)=g(t_m)+\sum_{j=1}^{m-1}\big[g(t_j)-g(\mu_j)\big]\ge0 .
$$

Equality forces $t_m=0$ and $\mu_j=t_j$ for every $j$. Then
$\langle u^\dagger u\rangle=\operatorname{Tr}K-\operatorname{Tr}K_0=0$.
Here $u$ also denotes the annihilation operator of the selected mode. Zero mean occupation puts that mode in its pure vacuum. A pure one-mode marginal factors from the **whole** extension.

Now minimize over **all splits** with $a+b\le s$ for any feasible $s$, and among minimizers take one using the fewest modes. If $a>N_A$, isolate $u$ on $A'$ and assign it to $B'$. This is the same pure Gaussian extension with a new grouping of auxiliary modes, with the same $\rho_{AB}$ and the same total count. Its cost is $S(C\setminus u)$. A strict decrease contradicts minimality. At equality one can instead discard the product vacuum, contradicting the least total count. This proves $a\le N_A$. By purity the cost also equals $S(BB')$, so the identical argument on the right gives $b\le N_B$.

For any proposed extension apply this result with its own total count as budget. Pad the resulting minimizer on each side with uncorrelated vacua to the split $(N_A,N_B)$. This gives a feasible cost at that split no higher than the original. The reverse infimum inequality is inclusion. Section 2 gives attainment there. No limit in the number of modes or in squeezing remains to be taken.

## 5. Companion result for fermionic mode restrictions

The same count holds in the finite fermionic setting of Conjecture 2 with the Gaussian mode-restriction convention. We spell out the convention because regrouping modes is essential. Use parity-invariant Gaussian density operators on the algebra of canonical anticommutation relations, allowing pure extensions of either definite parity. A subsystem is the algebra of its modes, with covariance restricted to their real Majorana subspace. Its entropy is computed in those modes, as in [Windt et al., §6](https://scipost.org/10.21468/SciPostPhys.10.3.066) and [Hackl and Bianchi, Table V](https://arxiv.org/abs/2010.15518). No assertion is made about a partial trace on interleaved qubit wires without the fermionic reordering.

In the convention with pure covariance $\Gamma^2=-I$, the feasible set at each fixed split is compact by orthogonality of the real skew pure covariance and the closed physical restriction. Feasibility at the prescribed counts follows by pairing each normal mode of the marginal with one auxiliary mode (probabilities $t,1-t$ for the occupied and empty levels, with pure pair $\sqrt{1-t}|00\rangle+\sqrt t|11\rangle$ in normal coordinates). Orthogonal coordinate changes preserve Gaussianity. Complementary mode entropies agree. Indeed, writing the two diagonal covariance blocks as $C_1,C_2$ and the off-diagonal one as $X$, purity gives $I+C_1^2=XX^T$ and $I+C_2^2=X^T X$. Their nonzero spectra agree, giving the same list of mixed normal modes.

On $AA'$ choose orthogonal normal coordinates, reversing one Majorana in a block if needed to make all normal occupations $0\le t_j\le 1/2$. This is a choice of coordinates for computing entropy. Now take $J$ to pair the two real directions in each block, including zero covariance blocks. When $a>N_A$, the same dimension argument gives an orthonormal pair $x,Jx$ in the original auxiliary real subspace. Its complement is orthogonal. A completion within the auxiliary and a passive completion within all normal coordinates calculate the same remaining entropy. After passive mixing, anomalous moments still vanish and the compressed occupation matrix satisfies $0\le K_0\le I/2$. Thus the interlacing argument holds with
$h(t)=-t\log t-(1-t)\log(1-t)$,
which is strictly increasing on this closed half interval. Equality again forces a pure factor, here a pure fermionic mode in the selected orientation. The same two contradictions prove the budget result and padding gives attainment.

If a particular total parity is required for the final purification, first do the comparison allowing both. With at least one final auxiliary mode, reflecting one auxiliary Majorana coordinate changes the Pfaffian sign of the pure covariance while leaving the physical block and all cost spectra unchanged. Both signs therefore have the same optimum at the prescribed split. This is an existence argument about covariances, with no need to implement a parity-changing control within a fixed sector. The empty physical system with no auxiliary modes has its trivial vacuum solution.
