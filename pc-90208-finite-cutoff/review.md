# Scope and independent checks within the project

[PC-90208](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90208) fixes an operator inequality, the nearest-neighbor convention and a liminf gap. This is an additional result for a subclass of the problem, with a finite exact formula also in a broader commuting setting. The proposal concerns the number of sites needed by this hierarchy. No improvement of the general noncommuting rate is asserted.

## Relation to earlier work

- [#2283, published proof](https://github.com/QingyunQian/OpenProblemHunter/blob/fac6b10fb2a901b7e827c17fc88b1abbe36e1096/problems/PC-090208-gap-sdp/proof.md) bounds the general error by a chain-dependent constant times $(\log n)/n$ at large $n$.
- [#2499, published proof](https://github.com/DTitovAI/physics-commons-research/blob/63f3ffc2e3b2172e349750142398bec19008adf2/pc-90208-surface-gap/proof.md) gives the chain-dependent $O(1/n)$ bound. These estimates alone allow strictly positive errors at every finite level.
- [Beigi, Section III](https://arxiv.org/abs/1105.1019) uses commuting sectors and a graph for ground spaces. We decorate all edges with positive as well as zero spectral data and lift a path potential directly into the original inequality. The proposed new claims are the finite cutoff, the order obstruction within the unique-ground-state class and the terminal-value criterion without uniqueness. The sources checked do not establish worldwide priority.

## Potential failure modes

**Quantum boundary factors.** Dropping off-diagonal parts of an arbitrary overlapping operator in an entangled basis could fail to produce a compatible pair of restrictions. Necessity of (3) follows from summing the actual inequalities on rings. Sufficiency constructs one common $Y$ by the path projectors with identities on the external halves. Parallel eigenvalues of different costs between the same two sectors must be kept.

For a direct example take sites consisting of two qubits. Use $h=I-|\Phi^+\rangle\langle\Phi^+|$ between the right half of one site and the left half of the next, with identities elsewhere. The unique zero-energy state is a chain of Bell pairs (injective tensor given by matrix units up to normalization). This is one sector with two loop weights, zero and one. The gap is one and already $Y=0$ works at $\delta=1$, since the remaining products are commuting projections. The ground subspace of a single bond has no nonzero product vector across the site cut: restriction to the active factors would have to be a pure Bell state, whereas a product input yields a product marginal. This tests the extension beyond interactions diagonal in a site product basis.

**Repeated offsets.** A short cycle in the window graph need not be a physical ring of sufficient length. Its repetition gives legitimate rings and keeps all offsets in (3) with multiplicity. For the binary interaction in §6, the all-one walk rules out every $R<M$. With $M=3$ the exact window inequalities at $n=3,4,5,6,7$ admit respectively $1,5/3,2,2,2$. Matching upper witnesses are the all-one word at 3 and 4 and a single island with long zero buffer thereafter. Dropping the factor of two in (1) fails the feasibility test at $n=5$.

**Several recurrent components.** With zero loops at both symbols and jump costs $1/2,1$, every positive periodic tour needs both transitions, giving gap $3/2$. If spaced more than $R$ apart they give ratio $(1/4+1)/(1/2+1)=5/6$. All other products are nonnegative. Replacing the cyclic optimization by the minimum weight of a single jump gives a wrong result. The case of an all-zero walk never enters the quotient.

**The role of commutation.** Even two rank-one projectors $|0\rangle\langle0|$ and $|+\rangle\langle+|$ have an anticommutator with determinant $-1/4$. The nonnegative scalar product argument cannot be applied to them. This is a limitation of the proof and gives no counterexample to general convergence.

[Exact arithmetic tests](check.py) implement difference inequalities directly for the finite examples and multiply two bond projections over the rationals. They check specific finite cases only. Independent external review is requested, especially for lifting potentials on overlapping windows and for the cutoff for long excursions.
