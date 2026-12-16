# Error bound for the full output law

Use the assumptions, notation and two stages in [architecture.md](architecture.md). First take $\zeta=0$. All expectations below are taken in the joint time-dependent state. No trajectory decomposition, reset of the external bath or assumption of independent blocks is used.

## 1. Exponential tails from a drift bound

Fix a block. Inside either stage set $W=\exp(w)$, $S=\exp(w/2)$ and $M=\langle W\rangle$. For any allowed noise term $B=K_\nu$ or $L_\nu$, only shifts of the integer weight between $-b$ and $b$ are possible. Indeed, expand on its physical sites in Paulis with operator coefficients on the bath, and use the syndrome triangle bound, also for the version with selectors. For each shift $l$ the part $\sum_j \mathbf1_{w=j+l} B\mathbf1_{w=j}$ has norm at most $\|B\|$, since the input and output subspaces are separately orthogonal. Thus
$$
 \|S^{\pm1} B S^{\mp1}\|\le c_b\|B\|.
$$
Conjugating the adjoint generator on $W$ by $S^{-1}$ on **both** sides, we obtain
$$
 \|S^{-1}i[K,W]S^{-1}\|\le 2c_b\|K\|,\qquad
 \|S^{-1}\mathcal D[L]^*(W)S^{-1}\|\le 2c_b^2\|L\|^2.
$$
For example the positive term becomes $(SLS^{-1})^\dagger(SLS^{-1})$. Each anticommutator term is a product of two such weighted factors, possibly using the opposite conjugation. These estimates are in terms of the norm of the full operator, without summing the norms of a Pauli expansion.

The ideal Hamiltonian and bath-only terms contribute zero. Cooling on other blocks does too. For a jump (3) the adjoint dissipator on $W$ is diagonal, with value $\kappa_{iP}(s,t)(e^{-1}-1)W(s)$ when enabled and zero otherwise. Summing and using (2) gives
$$
 \dot M\le A_b\lambda m M-a\langle w W\rangle.
$$
The scalar convexity inequality $\langle W\log W\rangle\ge M\log M$ applies to the spectral measurement of $W$, so
$$
 \log M(t)\le e^{-at}\log M(0)+(1-e^{-at}) A_b\lambda m/a .
$$
Here time starts at the beginning of the stage. At the very beginning $\log M\le m$, including on an adversarial input. At the end of preparation $\log M\le m/128$. On passing from the fine to the coarse syndrome, each fine representative is a candidate for its coarse sector. The two weights are simultaneously diagonal and the new weight is no larger. Hence $\log M\le m/128$ throughout the anneal as well.

Write $u=\lfloor m/64\rfloor$ and $q=\exp(-m/128)$. The probability of weight greater than $u$ on each block is at most $q$ by the exponential moment, at the end of preparation and throughout computation. We only need single-time probabilities.

## 2. Initialization of logical observables

Any fine syndrome with weight at most $u$ has a representative differing from the chosen coarse representative by a Pauli in the coarse centralizer, of weight at most $2u<m/12$. Thus the two agree up to scalar phase, and the corresponding fine line decodes to logical plus. This holds coherently throughout the good subspace. By the union bound the reduced decoded logical state has plus-product overlap at least $1-nq$. Its trace distance (half trace norm) to that pure state is at most $\sqrt{nq}$, by purification or the pure-state fidelity inequality. This accounts for preparation even with correlations to the residual syndrome and bath.

## 3. Transport of an arbitrary logical event

For an event of output strings, take its logical diagonal projector, propagate it backwards by the ideal schedule to time $t$, and lift by $\mathcal V$ with identity on **all** syndrome and bath registers. Denote this norm-at-most-one observable by $O(t)$. It commutes with syndrome projectors. Its time derivative cancels the intended Hamiltonian contribution.

Let $B$ be one noise Hamiltonian, one jump or its adjoint, including the cooling jumps. For a Pauli factor $P$ on any changed block and any syndrome $s$ there of weight at most $u+b$, let $s'$ be the output syndrome. Then $E_{s'}^\dagger P E_s$ centralizes the coarse checks and has weight at most
$$
 2u+4b\le m/16 < m/12 .
$$
It is a scalar. Consequently on such input columns the action in decoded coordinates is identity on the logical register times a map on syndromes and bath. Selectors preserve this property. It follows that $[O,B]$ vanishes on columns for which all touched blocks satisfy that enlarged cutoff. This argument works even when $O$ entangles different blocks.

Let $G$ project onto weights at most $u$ on those blocks. The Hamiltonian error commutator kills $G$. So does
$$
 \mathcal D[L]^*(O)=\big(L^\dagger[O,L]+[L^\dagger,O]L\big)/2,
$$
since $L$ increases the weight by at most $b$. These adjoint contributions are Hermitian. Thus each equals its compression to $I-G$ on **both** sides. Its absolute expectation is bounded by $2\|K\|$ or $2\|L\|^2$ times $\langle I-G\rangle$, at most the number of touched blocks times $q$ for the probability factor. This step avoids a square root of the tail per unit time.

Sum with (2) over the $n$ blocks. Each of the $3m$ cooling jumps per block has squared norm at most $\kappa_+$. Integration bounds the change in $\langle O(t)\rangle$ by $2nmT(\lambda+3\kappa_+)q$. This proves the first and third terms of (1) for the hypothetical perfectly decoded measurement.

## 4. Destructive readout

On each block choose a nearest word of $D$ to the reported string and output its coset in $D/C_X$, resolving ties deterministically. For a fixed pattern of at most $u$ classical flips per block, any basis vector of the form $E_s|z_L\rangle$ with $w(s)\le u$ is supported before flips within Hamming distance $u$ of the coset labelled $z$. After flips the distance to an original word is at most $2u$. Since $4u<m/12$, that word is uniquely closest. Thus the physical event effect agrees with the lifted logical projector on the full low-weight subspace. This holds also for randomized flips depending on the word, provided the cap always holds. The difference of effects is Hermitian of norm at most one and has only high-weight rows and columns. The extra error is at most $nq$.

Impose the cap artificially by suppressing flips on any block exceeding it. The true output changes with probability at most
$$
 n {m\choose u+1}p^{u+1}\le n(64e p)^{m/64}
$$
using a union over specified subsets of sites. This only needs the specified fault-set bound. If it is given for the actual experiment alone, first perform this clipping on that experiment, then compare the clipped classical channel to the same channel on the nominal experiment.

Finally, the variation-of-constants identity between actual and nominal joint channels bounds their diamond distance by the integrated generator error, since the interposed propagators are channels of norm one. A fixed clipped measurement therefore costs at most another $\zeta$ (a conservative convention). Taking the supremum over events gives (1).
