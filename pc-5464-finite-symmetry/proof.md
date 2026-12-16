# Which flux windings survive a finite internal symmetry?

Denis Titov · Independent researcher

## 1. A family with an exact answer

Let $G$ be any finite group with a specified quotient $\pi:G\to Q$, including $Q=G$. Write $h=|Q|$. On a ring of $L$ cells put the following fermionic orbitals per cell, with the corresponding unitary on-site action.

* **Spectators** form the regular complex representation $P=\mathbb C[Q]$ pulled back to $G$. Their one-particle Hamiltonian is zero.
* **Active orbitals** are a fixed sum of copies of irreducible complex representations $V_\rho$ of $G$. Each copy has one label $a\in\{-1,0,1\}$. On that copy the one-body Hamiltonian is $4I+S_\phi^a$, tensored with the identity on $V_\rho$. Here $S_\phi$ moves one step forward, with factor $e^{i\phi}$ on crossing the seam. A zero label contributes $5I$.

Use ordinary number-conserving second quantization, particle number $N=1+n$, $0\le n\le hL$, and subtract the scalar reference 4 **once** on this many-body space. Let
$$
 w=\sum_\rho w_\rho [V_\rho]\in R(G),\qquad
 w_\rho=\sum_{\text{copies of }\rho} a ,
$$
where $R(G)$ is the integral representation ring, with multiplication by tensor product. Identify elements with virtual characters.

**Theorem.** For this endpoint family the following condition is necessary for any continuous symmetry-preserving point-gapped homotopy at the specified number and for all twists:
$$
 \boxed{\quad \chi_w(g)=\chi_{w'}(g)\quad
          \text{whenever } \pi(g)^n=1 .\quad} \tag{1}
$$
It is sufficient by a path of local interactions for all sufficiently large $L$ if each irreducible of $G$ occurs at least once among the active copies. No spare copies, auxiliary particles or change to the local Hilbert space are then needed, even if every copy moves. Without the occurrence hypothesis it is sufficient after adjoining the same missing irreducibles with zero labels at both endpoints. This particular addition of active orbitals is the only stabilization asserted here. Necessity needs neither locality nor that hypothesis.

For quadratic paths alone the criterion is $w=w'$, even when only the fixed-number point gap is imposed. Both endpoints have minimum singular margin one. The interacting construction has uniform finite range and bounded incident term norms, conserves each cell's spectator count and has minimum singular margin at least $c/L$. For a changed $w$ this order is optimal within that extra count-preserving class, as shown in [margin.md](margin.md). There is no claim of a uniform thermodynamic gap for the reductions.

All constants may depend on the fixed orbital content and groups, uniformly over $n$. For a sequence $n(L)$, (1) applies size by size. The constructions use a finite menu of local rules with bounded block sizes, possibly chosen by size. The paths need not preserve translation by a single cell. This is a classification of the specified representatives in the stated path problem, not of arbitrary symmetry classes, spectator modules or higher-dimensional systems.

## 2. Necessary invariant and the stronger free obstruction

At any symmetry-preserving point-gapped family write the sector as a sum of $V_\rho\otimes M_\rho$. On each multiplicity space take the winding of the determinant of the shifted matrix. These integers, assembled as coefficients of $[V_\rho]$, are invariant by continuity. No eigenvector tracking is needed. On the one-body active multiplicity spaces the winding is $w_\rho$ since $\det S_\phi=(-1)^{L-1}e^{i\phi}$. These distinguish intrinsic point-gap classes in the unitary block setting. A spectrum avoiding a fixed line through the reference gives zero winding, by a logarithm on the two complementary half-planes and the trace of the matrix logarithm. Contributions from either line-gap image vanish, including under sums.

In a sector with $r$ active particles the shifted endpoint is $4(r-1)I$ plus an operator of norm at most $r$. For $r=0$ or $r\ge2$ the latter operator contracts to zero without closing the gap. At $r=1$ the shifted matrix is unitary, with the spectator factor
$$
 F_n=\bigwedge\nolimits^n P^{\oplus L}.
$$
Thus the endpoint many-body index is $w[F_n]$. In fact each propagating copy acts by a scalar spatial shift on all multiplicities in $V_\rho\otimes F_n$. For $g\in G$ put $f=\mathrm{ord}(\pi(g))$. Its permutation on spectator orbitals gives
$$
 \chi_{F_n}(g)=[z^n]\,(1-(-z)^f)^{hL/f}.
$$
This is nonzero exactly when $f\mid n$, also for $n=0,hL$. Equality of the indices is precisely (1).

A symmetric, number-conserving quadratic Hamiltonian commutes with separate particle numbers for the one-body isotypic summands, including both active and spectator copies of the same type. Indeed its one-particle operator intertwines the symmetry. Even if commutation is imposed on only the $N$ sector, the exterior Lie algebra representation is faithful for $0<N<\dim\mathcal H_1$. To see this, an off-diagonal entry can be read on two subsets differing in one orbital, while vanishing sums on all $N$-subsets force equal and then zero diagonal entries. At full filling there can be at most one active orbital in total, excluded for the nonempty active rings under consideration.

Weight the **ordinary** determinant windings for these population blocks by the corresponding monomials in independent variables $z_\rho$. The endpoint polynomial is
$$
 \left(\sum_\rho \dim(V_\rho)w_\rho z_\rho\right)
 \left([u^n]\prod_\rho(1+u z_\rho)^{L\dim P_\rho}\right),
$$
where $P_\rho$ is the spectator isotypic part per cell. The second factor is nonzero and the polynomial ring has no zero divisors. Hence $w=w'$ is necessary. For sufficiency permute equivalent copies continuously and cancel opposite shifts of the same type. For example multiply $\operatorname{diag}(S_\phi,S_\phi^{-1})$ on the right by a real plane rotation through $\pi/2$. At the end the square is $-I$, so the straight line to $I$ is invertible and contractive. The norm bound above protects other sectors throughout. Reversing cancellations reaches the target.

## 3. Integral separation of the lost characters

For $n=0$ or $h=1$ nothing can be lost. Otherwise set $v_p=\min(\nu_p(n),\nu_p(h))$ for $p\mid h$ and let
$$
 B_p=\{g:\nu_p(\mathrm{ord}(\pi(g)))>v_p\}.
$$
Write $K_p$ for virtual characters supported on $B_p$. We need the **integral** equality
$$
 \{\xi\in R(G):\xi=0\text{ off }\bigcup_p B_p\}=\sum_p K_p . \tag{2}
$$
Splitting a complex class function by conjugacy classes would not prove this.

First, some power of $p$ times the indicator of the complement of $B_p$ belongs to $R(G)$. Put $a=h p^{v_p}/p^{\nu_p(h)}$. For $j$ prime to $p$ evaluate the character of $\bigwedge^j P$ at $g^a$. This is a virtual character of $g$: for any representation the power sum of the eigenvalues is an integral polynomial in elementary symmetric functions by the Newton recursion, and these are exterior characters. The image of $g^a$ has order a power of $p$. By the cycle formula the answer is
$$
 {h\choose j}\,\mathbf 1_{G\setminus B_p}.
$$
Take $j=1$ and $j=\ell^{\nu_\ell(h)}$ for every prime $\ell\mid h$ other than $p$. The gcd of the coefficients divides $h$, and is prime to each such $\ell$. Modulo $\ell$ the coefficient at degree $j$ in $(1+z)^h=(1+z^j)^{h/j}$ is $h/j\ne0$. Bézout proves the assertion, hence also the corresponding statement for $\mathbf 1_{B_p}$.

For any fixed prime $\ell\mid h$ split $\xi$ by taking its part on each $B_p$ for $p\ne\ell$ in succession, removing the part already taken. The residue is supported on $B_\ell$. Multiplying by a product $d_\ell$ of powers of those $p\ne\ell$ clears every denominator, so $d_\ell\xi\in\sum K_p$. The gcd of these $d_\ell$ over $\ell\mid h$ is one. Another Bézout combination proves (2).

Each piece is $[V]-[W]$ with actual representations of the same dimension (evaluate at the identity). For a **single cell** containing $c$ spectators with $p^{v_p+1}\nmid c$ we have
$$
 V\otimes\bigwedge^c P \ \simeq\ W\otimes\bigwedge^c P . \tag{3}
$$
Indeed on $B_p$ the exterior character vanishes, and elsewhere $V,W$ already agree. For any nonzero piece, $v_p=\nu_p(n)<\nu_p(h)$, so at least one such cell occurs on every occupation background of total $n$. All intertwiners can be chosen unitary by polar decomposition. This is where we replace translations of abelian charges by maps between possibly reducible tensor products.

## 4. Reflect a pair of opposite streams

First work at one active particle. In every block of a partition into bounded consecutive blocks there is a port of type $V$ moving forward one block and a port of type $W$ moving backward one block. The locations within blocks can differ. Put the seam between blocks. Write $T$ for this pair of shifts with its physical twist. The background consists of the spectator counts on individual cells. Designate a block as a reflecting block if it contains a cell satisfying (3)'s count test, using the first such cell there. The rule is a local projection and can be used simultaneously on all backgrounds. At least one block reflects.

At a reflecting block use a fixed intertwiner $A_c$ in (3) on the ports and the chosen cell only. The departure unitary there is
$$
 C_c(\theta)=e^{i\gamma(2\theta/\pi)}
 \begin{pmatrix}
 \cos\theta\,I &-\sin\theta\, A_c^\dagger\\
 \sin\theta\, A_c &\cos\theta\,I
 \end{pmatrix},\qquad 0\le\theta\le\pi/2.
$$
Elsewhere use identity. Multiply $T$ on the right by this direct sum. This is a unitary on the one-active space with spectators. It preserves symmetry and each spectator count. At the last angle each directed segment between consecutive reflectors is traversed out and back. A traversal round of $2s$ steps, $s$ the separation in blocks, uses precisely two reflections. Opposite seam phases cancel, also for a single reflector where $s$ is the entire ring length in blocks.

The return matrix on a fiber at the start of the round is $e^{2i\gamma}U$ where $U$ is a product of the two signed intertwiners. It acts nontrivially only on the port and at most two spectator cells. The two maps need not commute. Only a **finite** list of unitaries up to tensoring identities occurs, including same-cell returns. Choose one $\gamma$ so all these spectra after the phase stay at angular distance at least $\eta>0$ from $+1$. If $z$ is a step eigenvalue on the segment then $z^{2s}$ is in such a spectrum, by restriction to a nonzero fiber and cyclic conjugacy. Hence $z$ stays at angular distance at least $\eta/(2s)$ from $-1$. On the straight interpolation of this final unitary to identity the minimum singular value is at least $\sin(\eta/(4s))\ge c_*/L$ by normality. Throughout, operator norm is at most one. This cancels the two streams.

The matrices are defined on the spectator Fock space by the same rules even outside the targeted filling. No lower bound for the interpolating singular values there is needed. The norm bound there **is** needed and holds even on backgrounds with no reflector, since a unitary is interpolated to identity.

## 5. Local implementation without spare orbitals

Choose a bounded block length $b$, large enough as specified below. For large $L$ partition the ring into lengths from $b$ through $2b-1$. The shift on one copy first moves the last site of each block to the first of the next, while all other sites move internally. Postcompose by the inverse cyclic permutation within each destination block. This turns the shift into a shift on just the last ports and identity on all others. The inverse moving direction is obtained by inverting this whole path. The block permutation is connected to identity by a block unitary path, for example by a Hermitian logarithm. Thus both directions compress with unit singular margin and the correct seam phase. The idle and moving copies of each type can be rearranged by within-block conjugations.

First reduce equal-type opposite pairs. Use (2) to write $w-w'=\sum_p([V_p]-[W_p])$. To subtract one such difference, create forward $W_p$ and backward $W_p$ by reversing a same-type cancellation. Also create forward $V_p$ and backward $V_p$ the same way. Cancel the forward $V_p$ against the backward $W_p$ by `4. This leaves net $[W_p]-[V_p]$. At the end cancel same-type pairs and reorder. Reverse the target's compression and reductions. Only a finite number of extra idle copies at a time is needed. There are finitely many endpoint labels and patterns of $v_p$. Choose one integral decomposition per pattern and endpoint pair. Since all irreducibles occur, the number of idle copies of each type after compression grows at least as $b-1$. Thus one fixed $b$ suffices for all sizes.

For the lift regard the shifted one-active matrix as $Y=(Y_{ij})$ with operator entries on spectators. Use
$$
 H=4N_{\rm act}+\sum_{ij}a_i^\dagger Y_{ij}a_j
$$
with active creation and annihilation operators. Local number-preserving spectator matrix units are even fermion operators. Thus each term is local to a bounded block or two neighbouring blocks with a uniform bound on the incident sum of norms. Operators carrying the active particle across the seam have exactly the physical signed twist, since spectator numbers stay fixed on each cell. The entries commute with active operators, but need not commute with one another. On the $r$-active sector the sum is the restriction of $\sum_{k=1}^r Y^{(k)}$ acting on labelled active factors with a **shared** spectator space. The sum respects antisymmetry and its norm is at most $r$ by the triangle inequality before restriction. Subtracting 4 once leaves singular margin at least $3r-4\ge2$ for $r\ge2$ and 4 at $r=0$. At $r=1$ the targeted spectator number is exactly $n$. This completes sufficiency.

## 6. A noncommuting example

Take $G=Q=S_3$. The standard two-dimensional representation has character $(2,0,-1)$ on identity, transpositions and three-cycles. Trivial plus sign has $(2,0,2)$. A forward standard copy can be exchanged for a forward trivial plus a forward sign copy exactly when $3\nmid n$. The remaining copies are idle and the total orbital content is the same. By contrast a forward trivial cannot be exchanged for a forward sign when $2\mid n$. At $n=2$ this gives both a genuine loss and a surviving distinction of equal-dimensional free labels. The result is not determined by total winding alone.
