# Insulated gas and the independent-carrier test

This is part of the [proof](proof.md). The transfer argument follows the method of [S. Purohit, §§10.1–10.2, Theorem 6](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.pdf). We give the details for the moving complete encounter graph, arbitrary odd $n\ge3$ and the ballistic variables.

Disable the thermal and positional operations. Keep the mechanical turns, so the particles follow the same unfolded lanes. After time $2L$ the entire translational state has returned. On each such circuit every unordered pair meets twice, once with each orientation. The meeting word repeats for fixed starting positions. It includes all edges of a connected graph. Exceptional coincidences can be discarded, or disjoint meetings performed in either order.

Fix the translational state and total internal energy $Q>0$. Uniform phases times uniform measure on the energy simplex $\sum E_i=Q$ is invariant under the circuit map. This is the conditional Liouville law. We prove mixing on this whole fibre, including all internal phases.

## 1. Products and digit choices

A circuit is a finite list of free rotations and maps (2). For fixed digits the internal energy column transforms by the time-ordered product of the matrices $M_d$ extended by identities. These matrices have column sums one and diagonal entries at least $1/n$. At a contact with a chosen label $o$, one can direct mass to $o$ by using digit $0$ or $n-1$ as appropriate, retaining its entire old mass there and sending fraction $(n-1)/n$ of its partner to it. Over a circuit, choose these digits for every contact with $o$. Each initial column then delivers at least $\eta=n^{-K}$ to $o$, where $K=L(L-1)$ is the number of meetings. One may follow the diagonal up to the first direct contact. Thus for products of $j$ such prescribed circuits
$$
 \|M-e_o{\bf1}^{\mathsf T}\|_{1\to1}\le2(1-\eta)^j . \tag{2a}
$$
Here $e_o$ is a coordinate vector. Under uniform phases all branch strings have their product probabilities. Such a circuit has probability at least $n^{-K}$. With arbitrary digits, writing $\chi(M)$ for the operator norm in $\ell^1$ restricted to zero-sum columns, we have $\chi\le1$. For a circuit with the prescribed digits $\chi\le1-\eta$ by common row subtraction. Consequently for $j$ random circuits
$$
 \mathbb E\chi(M)\le(1-\eta n^{-K})^j . \tag{2b}
$$

## 2. The phase factor loses memory

Let $\Phi$ be the circuit map on the phase torus. It is a continuous piecewise affine covering of degree $n^K$. Its inverse derivatives on regular pieces of an iterate are $M^{\mathsf T}$. The corresponding transfer operator $P$ averages over the inverse images with equal weights. We claim $P^j h\to\int h$ in $L^1$ for every integrable $h$.

First take a Lipschitz function with constant $C$ for the maximum metric. All iterates have the same Lipschitz bound, by lifting paths and using the row-stochastic inverse derivatives. The iterates are uniformly bounded and $\|P^j h\|_2$ decreases to a limit. Let $g$ be any uniform subsequential limit. For each positive integer $k$ take a further subsequence of the iterates $k$ steps earlier, converging uniformly to $f_k$. Then $P^k f_k=g$ with equal $L^2$ norms. Equality in the conditional variance inequality gives $f_k=g\circ\Phi^k$ almost everywhere, hence everywhere by continuity.

For almost every target phase $v$, simultaneously for all $k$ and every local inverse branch with preimage $w$, differentiation gives
$$
 \nabla g(v)=M\nabla f_k(w),\qquad
 {\bf1}^{\mathsf T}\nabla f_k(w)={\bf1}^{\mathsf T}\nabla g(v).
$$
Indeed the cuts and images of the Lipschitz nondifferentiability sets are null, and there are countably many iterates. Every digit word occurs among these preimages off null sets. The norms $\|\nabla f_k\|_1$ are at most $C$. Choose words as in (2a) for each possible $o$ and let $k$ grow. Then $\nabla g(v)=e_o{\bf1}^{\mathsf T}\nabla g(v)$ for all $o$. This forces zero gradient. Lipschitz continuity gives constancy, with value $\int h$. Compactness now gives uniform convergence of the sequence. Approximation and contraction give the $L^1$ claim.

## 3. Mixing on the fibre

Take bounded Lipschitz observables $F,H$ of phases and internal energies with the conditional invariant law. To evaluate $H$ at circuit $k>j$, replace the energies at $k-j$ by any fixed simplex point, leaving the phases and all later digits unchanged. This makes an expected error at most $2Q\,{\rm Lip}(H)(1-\eta n^{-K})^j$ by (2b). The modified evaluation is a bounded function of the phases at $k-j$ alone. For fixed $j$, its correlation with the initial $F$ tends to the product of means by Section 2, applied to the initial phase density weighted by the energy average of $F$. Let $j$ tend to infinity to remove the error. This proves mixing, extending by density. In particular no measurably defined invariant can distinguish internal states on this fibre outside a null set.

## 4. What this excludes

A change to independent energy-carrying coordinates for the bulk must preserve separate energies along the insulated mechanical motion, possibly as an unordered list if labels pass through each other. The turns here simply continue the unfolded motion when the devices are removed. Sorting such a finite list gives measurable invariants of a circuit. At fixed flight data every one is a function of $Q$ alone. Thus the heat in the internal variables cannot be divided into independently variable conserved shares. This also excludes partitions into groups of internal carriers with separately variable energies. At fixed flight data and $Q$ even the energy in any specified nonempty proper subset of the oscillators has positive conditional variance and its circuit autocovariance tends to zero.

For a canonical normal-mode reduction one can count ranks without fixing flight data. In a regular open chart all smooth first integrals depend on the internal variables only through $Q$, by the conditional result and continuity (use local coordinates on each fibre and Fubini). Among commuting such integrals there can be at most $L+1$ independent differentials. On the $2L$ translational coordinates their restrictions at fixed $Q$ are isotropic for the Poisson pairing, hence of rank at most $L$, and allowing $dQ$ adds at most one. An independent mode for every canonical pair would require $2L$ for regular positive actions. For a locally permuted list work off the coincidences or take symmetric polynomials of the mode energies.

The model does have ballistic labels and a conserved total internal energy. These facts are essential to its interpretation. The ballistic momenta make an identically cancelling round-trip contribution to conduction. A putative single collective factor containing the entire mixing internal system would still have to implement its interacting energy transport. It would give no reduction to independent heat carriers. Neither a general ban on canonical coordinate changes nor mixing of the translational variables in the insulated gas is asserted.
