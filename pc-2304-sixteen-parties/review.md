# Comparison and internal review

## Sources

- [Christandl, Durhuus and Wolff, Tip of the Quantum Entropy Cone](https://arxiv.org/abs/2306.00199) provides context on the difference between entropy vectors and their closure. The question here concerns the closed cone with arbitrary finite local dimensions.
- [Peng, Nonpolyhedrality of the quantum entropy cone, v1](https://hexagonmath.org/pdf/2612.02058v1), specifically Theorems 1–3, §2, Table 1, Lemmas 6–10 and Proposition 11, is the immediate basis of this work. His first threshold is twenty parties. His result beginning at twelve excludes a particular proposed description by basic inequalities. The latter statement alone leaves open the existence of some *other* finite description. The present threshold of sixteen concerns impossibility of **every** finite homogeneous linear description.
- [Kaced and Romashchenko](https://arxiv.org/abs/1207.5742) discusses essential conditionality. The curve and the four-variable notation used here follow Peng. [Linden and Winter](https://arxiv.org/abs/quant-ph/0406162) is background on constrained quantum inequalities. [Krausch, PC-296, issue 68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68) addresses candidate inequalities, a different question from finite generation of the dual cone.
- A general consistency check used in our earlier [PC-4369](https://github.com/OpenRSI-Foundation/physics-commons/issues/3062) prompted testing all required factorizations against *one* schedule. This is a transfer of a diagnostic. No quantum entropy theorem is imported from that submission.

## What changes

Use a preimage of the closed cone under a linear map. For classical distributions the map has a direct realization by repeated labels, including one ordered pair at each end. There is no implication that a general quantum vector on the section admits classical copies. The inequalities are derived on arbitrary approximating states.

The extra term $(s-1)(s-2)Q$ precludes claiming the full original family on the section. It vanishes on $P=Q=0$, which suffices for the finite-generator contradiction. It pays for the elimination of two parties in group 2. Independently, the two joint auxiliary parties replace four controls. They are traced out, so their internal label decomposition is immaterial. The data-only projection gives the required lower bound on total entropy after this trace. The number of original parties in the section is independent of the path length.

## Attempts to falsify the reduction

1. **Discarding controls.** A bound on the largest eigenvalue of a joint state need not survive the partial trace. The proof uses a positive-order bound *before* clipping the data marginal. Commutation with the complete data product allows the auxiliary tests to go first. This would fail for a first projection that mixed controls and data.
2. **Incompatible tests.** The filters producing the output stay fixed for all rows. The script enumerates suffixes for paths of lengths 2 through 6, checking equality of the final supports and that each unselected operation can move earlier on disjoint registers. The general proof uses incidence, also at both ends. Neither a cyclic rearrangement on overlapping parties nor multiplication of independent edge success probabilities is permitted.
3. **Signs and conditioning.** Quantum conditional entropies may be negative. Only their weights are required to be nonnegative. The exact test uses each basis coordinate separately and the degenerate value $s=2$, where the changed row originally had weight zero. The analytic identity holds at all $s$ by (2) and the row substitution.
4. **Limit order.** Equality of repeated entropies is imposed only on the limiting linear inequality. Typicality estimates are applied at fixed dimension and fixed $s$. The proof takes no projection of the cone to a lower-dimensional *nonclosed* image in the finite-generator step.
5. **Size of the obstruction.** On the four-atom curve the coefficient of $\epsilon\log(1/\epsilon)$ in $R$ is negative. An initial diagnostic had its sign reversed. Enumerating new symbols corrected it to $-1$. The proof needs only finiteness of $R$ at fixed input and uses the coefficients $0,0,+1$ in $P,Q,\mathcal D$.

No earlier identical sixteen-party claim was identified in the sources checked. The literature comparison is not an independent priority determination. The [computations](checks.txt) and [scalar lemmas](Bounds.lean) cover only parts of the proof. Independent review should concentrate on (7)–(12) and the use of joint auxiliary parties.
