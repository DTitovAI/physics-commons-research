# A coupling-independent trial state for interacting collective spins

Denis Titov · Independent researcher · Physics Commons PC-5980

## The preparation and its optimal guarantee

Take \(n\) spin-\(1/2\) sites. There are \(b\) specified groups of sizes \(n_1,\ldots,n_b\) and \(h\) individually addressed sites, so \(\sum_i n_i+h=n\). A Hamiltonian \(H\) commutes with each permutation inside each group, independently. It may mix magnetic quantum numbers and couple different groups and individual sites. The group assignment is supplied as model data. As in the public question we assume polynomial description, normalization and simulation cost. A simple realization is collective isotropic exchange within and between magnetic sublattices, with fields; more generally polynomially specified anisotropic collective couplings are allowed. The number of groups is fixed and \(h=O(\log n)\).

Put \(D_N=\lfloor (N+2)^2/4\rfloor\) and \(L=2^h\prod_i D_{n_i}\). There is a single mixed preparation, using the group assignment alone, whose weight in the true ground **space** of every such Hamiltonian is at least \(1/L\). The optimal worst-case weight over all coupling-independent density operators is exactly \(1/L\). Even sums of two-body exchange magnets in fields attain the minimax upper bound. This is an inverse-polynomial guarantee in \(n\).

**Construction.** For one group of \(N\) spins choose uniformly from the labels
\[
  r=0,\ldots,\lfloor N/2\rfloor,\qquad d=0,\ldots,N-2r.
\]
Here the distribution is uniform over individual pairs \((r,d)\). Make singlets on \(r\) prescribed disjoint pairs, e.g. the first \(2r\) sites. On the remaining \(N-2r\) spins prepare the normalized equal superposition of binary strings of weight \(d\), the Dicke state. Take these choices independently for each group. Put the other \(h\) sites in the maximally mixed state. For one group of 100 spins the guarantee is \(1/2601\).

**Lower bound.** Schur–Weyl decomposition for spin-\(1/2\) gives
\[
 (\mathbb C^2)^{\otimes N}
  =\bigoplus_{s=N/2-r} V_s\otimes M_s.
\]
Here \(V_s\) is the spin-\(s\) space, of dimension \(2s+1\), and \(M_s\) is the corresponding irreducible permutation space. Different \(s\) label inequivalent permutation representations. Singlet pairs have spin zero. For each fixed \(r\), the symmetric states on the remaining \(2s\) sites therefore give one orthonormal copy of \(V_s\), with a single unit multiplicity vector \(\eta_s\) for all magnetic labels. Different \(s\) are orthogonal by total spin. The number of labels is \(D_N\), by summing odd numbers up to \(N+1\) when \(N\) is even, or even numbers when \(N\) is odd.

By the commutant decomposition, \(H=\bigoplus_{\vec s} H_{\vec s}\otimes I_{M_{\vec s}}\), where \(H_{\vec s}\) acts on \(\bigotimes_i V_{s_i}\otimes(\mathbb C^2)^{\otimes h}\). Write \(P_{\vec s}\) for its projector at the global lowest energy, allowing \(P_{\vec s}=0\). The trial has the identity divided by \(L\) on these active spaces, tensored with one rank-one multiplicity projector in each sector. Consequently
\[
  \operatorname{Tr}(\Pi_0\rho)=L^{-1}\sum_{\vec s}\operatorname{rank}P_{\vec s}\ \ge L^{-1}.
\]
No ground-state vector or spectral gap is needed by the preparation. The irreducible decomposition and its efficient quantum implementation are established results. [Bacon, Chuang and Harrow](https://arxiv.org/abs/quant-ph/0407082)

**Uniform resource count.** Count the intervals of \(d\) for the possible \(r\), then sample one integer below \(D_N\) and decode it into \((r,d)\). Fair-bit rejection uses fewer than two attempts in expectation. A cap of \(O(\log(b/\epsilon))\) attempts per group gives total sampling error at most \(\epsilon/2\) by a union bound, using an arbitrary fallback label on failure. Singlets take a constant number of gates per pair. Standard Dicke circuits for a fixed label use \(O(N^2)\) elementary gates. Their rotation angles can be computed to \(p\) bits in polynomial time from \(N,d\) and the running indices. Approximate their rotations in Clifford+T to operator errors summing to \(\epsilon/2\). Approximation, gate selection and classical sampling all take polynomial worst-case resources in \(n,\log(1/\epsilon)\); classical randomness and choices can equally be retained coherently in discarded ancillas by reversible controlled preparation. In particular, taking trace-distance error at most \(1/(2L)\) leaves at least \(1/(2L)\) ground-space weight. Independent phase estimation then needs \(O(L\log(1/\delta))\) trials for a ground-branch sample with probability at least \(1-\delta\), at inverse-polynomial energy resolution and constant conditional phase-estimation success. This does not require a gap to prepare the state. [Bärtschi and Eidenbenz](https://arxiv.org/abs/1904.07358)

**Minimax upper bound.** In one group let \(\mathbf J=\sum_i\mathbf S_i\), choose an allowed spin \(s\) and a unit direction \(\mathbf u\), and set
\[
 H_{s,\mathbf u}=\mathbf J^2-(2s+1)\mathbf u\cdot\mathbf J+s^2 I .
\]
This is an isotropic two-body all-to-all exchange interaction in a uniform field, up to an additive scalar. On spin \(t\) and magnetic number \(m\) along \(\mathbf u\), its energy equals
\[
 t(t+1)-(2s+1)m+s^2=(t-s)^2+(2s+1)(t-m).
\]
Hence the ground projector is \(|s,s_{\mathbf u}\rangle\langle s,s_{\mathbf u}|\otimes I_{M_s}\) in sector \(s\), and zero elsewhere. Averaging the direction uniformly gives \(I_{V_s}/(2s+1)\) by irreducibility. Draw \(s\) with probability \((2s+1)/D_N\); the average ground projector is \(I/D_N\). Choose these tests independently across groups, and use fields of independent signs on the \(h\) remaining spins. The sum Hamiltonian has a product ground projector, with average \(I/L\). Therefore each candidate fixed trial has worst-case weight at most \(1/L\). The same infimum bound holds with rational directions encoded to arbitrary precision, by density and continuity. A finite ensemble with polynomial descriptions also suffices. Each matrix entry of the spin-\(s\) coherent projector is a polynomial of degree at most \(2s\le N\) in \(\mathbf u\), since it is the symmetric restriction of \(((I+\mathbf u\cdot\boldsymbol\sigma)/2)^{\otimes 2s}\). Average first over \(N+1\) equally spaced azimuths. This integrates exactly all azimuthal Fourier modes through order \(N\). The remaining azimuthal mean of each monomial is a polynomial of degree at most \(N\) in \(z=\cos\theta\): a nonzero mean uses even powers of both transverse coordinates. Gauss–Legendre quadrature with \(\lceil(N+1)/2\rceil\) nodes integrates that polynomial exactly on \([-1,1]\). The directions can be encoded by a root index of a degree-\(O(N)\) Legendre polynomial and an azimuth index, with coordinates computable to arbitrary precision in polynomial time.

A fixed pure state cannot even give a strictly positive uniform lower bound on one group when \(n\ge1\). The \(s=n/2\) tests have unique product ground states \(|v\rangle^{\otimes n}\) parametrized by a single qubit \(v\). The amplitude of a fixed trial along these states is, up to conjugation, a homogeneous binary polynomial of degree \(n\). It is identically zero or has a projective root over \(\mathbb C\), including the point at infinity. The universal preparation above uses a mixed state.

## What a small breaking of permutation symmetry can do

For \(n=2m\), take the collective antiferromagnet \(H_0=\mathbf J^2\). For a perfect matching \(M\) of the spins and any \(\eta>0\), set
\[
 H_M=H_0+\frac{\eta}{m}\sum_{(i,j)\in M}P_{\mathrm{triplet}}^{ij}.
\]
The perturbation is two-body and its operator norm is at most \(\eta\). Its pair terms are positive projections. Their common kernel is exactly the product of singlets on the matching. That state has spin zero, so it is the unique ground state of \(H_M\). The uniform average of these rank-one projectors over all matchings is supported on the spin-zero sector and commutes with every permutation. This sector carries a single irreducible permutation representation, of dimension
\[
 C_m=\binom{2m}{m}-\binom{2m}{m-1}=\frac1{m+1}\binom{2m}{m}.
\]
The dimension follows by subtracting the dimension at magnetization one from the dimension at magnetization zero in the spin decomposition. By Schur's lemma and unit trace the averaged projector is \(\Pi_{s=0}/C_m\). Thus **the best weight guaranteed by one trial independent of the matching is exactly \(1/C_m\)**. The average gives the upper bound, and \(\Pi_{s=0}/C_m\) attains it. This becomes exponentially small for large \(m\) even with arbitrarily weak symmetry breaking. If the matching is used as input, its ground state can instead be prepared directly with \(m\) singlet gates. The familiar singlet valence-bond basis underlies this construction. [Beach and Sandvik](https://arxiv.org/abs/cond-mat/0605103)

## A correlated magnet and the square in the registered verifier

For two groups of \(N\) spins each, the Lieb–Mattis antiferromagnet \(H=\mathbf J_A\cdot\mathbf J_B\) furnishes a correlated example. For spins \(a\ge b\), the minimum over total spin is \(-b(a+1)\), obtained at total spin \(a-b\). Thus the ground state is the unique singlet of the two maximal spins \(a=b=N/2\), each occurring with multiplicity one. In that singlet the \(N+1\) opposite magnetic-number pairs appear with equal absolute amplitudes, by the spin-singlet Clebsch–Gordan formula. The simple opposite-polarization Néel product has exact ground-space weight \(1/(N+1)\); the sublattice entanglement entropy of the ground state is \(\log(N+1)\). This model and its connection with Néel states are known. [Rademaker](https://arxiv.org/abs/1909.09663)

The registered verifier specifies open, even-sided, spin-\(1/2\) square lattices at \(J_2/J_1=1/2\). For a \(2\times2\) lattice in \(J_1=1\) units take \(A,B\) to be the opposite-corner pairs, and \(\mathbf J=\mathbf J_A+\mathbf J_B\). Summing the four edges and two half-strength diagonals gives
\[
 H=\tfrac12\mathbf J^2-\tfrac14(\mathbf J_A^2+\mathbf J_B^2)-\tfrac34 I.
\]
Coupling two spins \(a,b\in\{0,1\}\) gives a unique singlet \(a=b=1,t=0\) at energy \(-7/4\), gap \(1\). The Néel product has ground weight \(1/3\). The exact four-spin matrix calculation independently constructs all spectral projectors. Larger square lattices do not admit arbitrary independent site permutations within the two sublattices; the asymptotic registered target remains open here. [Public card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5980) · [Exact square spectrum](square.json)

## Contribution and verification

The public card permits a specified scalable family. The construction, sharp uniform guarantee, and matching perturbation answer it for collective magnets. Permutation-symmetric many-body Hamiltonians already admit efficient classical ground-energy algorithms. The present statements quantify what a single trial can guarantee before the couplings are used; they establish no computational advantage over those algorithms. [Anschuetz, Bauer, Kiani and Lloyd](https://arxiv.org/abs/2211.16998) · [Motivating quantum chemistry question](https://arxiv.org/abs/2208.02199)

A previous inverse-polynomial guarantee is already implicit in the universal permutation-invariant state bound of Hayashi and Tomamichel. For one group of qubits their equation (2.4) reads \(\tau\preceq\binom{N+3}{3}\omega\) for all permutation-invariant density operators \(\tau\). Apply it to the normalized ground-space projector and take its trace on the ground space. The resulting lower bound is \(1/\binom{N+3}{3}\), or \(1/176851\) for \(N=100\). Optimizing for ground-space weight specifically gives \(1/2601\), almost 68 times this direct bound. This compares two guaranteed probabilities for a fixed-size example. The minimax construction also supplies the polynomial circuit, saturating magnet family and perturbation limitation above. [Hayashi and Tomamichel, equation (2.4)](https://arxiv.org/pdf/1408.6894#page=5)

A closer comparison is Hayashi's earlier universal state, which assigns equal probability to the \(q=\lfloor N/2\rfloor+1\) spin sectors and is maximally mixed inside each sector. Its actual worst-case ground weight is \(1/[q(N+1)]\): a rank-one active projector in sector \(s\) has weight \(1/[q(2s+1)]\), with equality at the highest spin in a uniform field. Our reweighting takes sector \(s\) with probability \((2s+1)/D_N\) and attains the optimum. At 100 spins this raises \(1/5151\) to \(1/2601\), a factor \(101/51\), about 1.98, relative to that concrete earlier state. The increase for this closer comparator is the appropriate numerical comparison for state preparation. [Hayashi, equations (4)–(5)](https://arxiv.org/pdf/0805.4092#page=4)

The Python programs test actual spin vectors, rotated ground projectors, the matching average and the lattice Hamiltonian with exact arithmetic. Four elementary identities and bounds were also checked locally in Lean. The submitted material contains no full Lean theorem for the registered lattice series. [Reproduction](README.md)
