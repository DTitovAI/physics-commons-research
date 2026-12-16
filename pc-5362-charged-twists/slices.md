# 5. Charged cuts for interactions of bounded body order

Continue [Sections 1–4](proof.md). Here the relevant separation can differ from the diameter. We give sufficient hypotheses that can be checked directly on interaction coefficients.

Expand each translate type into products of matrix units of individual circle charges \(a_1,\ldots,a_j\) at increasing positions, \(j\le p\), \(\sum a_i=0\). The cost in absolute coefficients is bounded by a uniform multiple of the interaction norm. Keep the original support labels so that identities or diagonal factors cause no regrouping issue. Remove all terms where all individual charges vanish. A gap between consecutive sites is **active** if the partial sum of charges to its left is nonzero. Assign the term to the leftmost longest active gap, of length \(s\). There is always such a gap for a retained term. Anchor the last site on its left at 0 and the first site on its right at \(s\).

A slice \(\sigma\) specifies all the labels and positions on the left relative to 0 and all on the right relative to \(s\). Only \(s\) varies. Set \(j_\sigma(s)=0\) where the assignment rule fails. The factors \(U_\sigma,\tau_s V_\sigma\) on opposite sides have opposite nonzero charges, with zero expectation. Define \(c_\sigma(s)\) as their correlation. For each \(R\) either of the following tests suffices if applied over all scales to a part of the interaction. Their sum may cover the full interaction.

* **Square sum test** \(\displaystyle \sum_\sigma\left(\sum_{s\in I_R}|j_\sigma(s)|^2\right)^{1/2}\le C/R.\)
* **Variation test** Decompose \(j_\sigma(s)=\sum_\lambda e^{i\lambda s}b_{\sigma\lambda}(s)\) on \(I_R\) with
\(\displaystyle \sum_{\sigma,\lambda}(\sup_{I_R}|b_{\sigma\lambda}|+\operatorname{Var}_{I_R}b_{\sigma\lambda})\le C R^{-\beta}\)
for some \(\beta>1\).

The first test includes coefficients of order \(s^{-3/2}\) on a fixed finite set of shapes. The second includes products on arbitrarily separated blocks of fixed internal diameter with ordinary power-law envelopes of exponent \(>1\). Indeed, for all sufficiently large separations the interblock gap is chosen if the two blocks transfer charge. If the individual blocks are neutral, the active gaps are bounded, their coefficient sums are finite and the same conclusion holds. Finitely many small separations cost \(O(1/L)\). For instance these criteria allow a spin vector on one side multiplied by a rotationally invariant bond, coupled to a spin vector on the other. They allow transfer of nonzero charge by the long-range term.

### Uniform phase estimate

In (4) replace the phase by \(\Phi(x,s)=\sum_i a_i\theta_L(x+x_i(s))\), defining \(F_{L,\sigma}(s)\) accordingly. We prove (5) uniformly for any slice represented on \(I_R\), including its unassigned values within the interval. Every active gap is then at most \(2R\). Inactive gaps can be arbitrarily large. Telescoping with partial charge sums gives \(|\Phi|\le C R/L\). Only \(pL\) translates can have nontrivial phase modulo \(2\pi\), since outside the ramp all individual charges are integers. For \(R\le L\), changing \(s\) by one moves all right sites by one and hence changes \(\Phi\) by at most \(C/L\) for at most \(pL\) shifts. The sine along this increment is bounded by \(C R/L\). This proves both parts of (5) in this range.

For \(R>L\) write \(e^{i\Phi}=u(x)v(x+s)\). Each of \(u-1,v-1\) has \(\ell^1\) norm \(O(L)\), and each has total variation \(O(1)\) by adding the variations of individual ramp factors. The linear terms in the product expansion sum to constants. The remaining convolution has variation at most \(\|u-1\|_1\|\Delta v\|_1=O(L)\). This proves (5) for all scales.

### Summation

For the variation test the calculation of Section 4 applies slice by slice, with the specified sum over variations and the constant \(K_p\) in (2). For the square sum test put
\[
 \epsilon_R=\sup_\sigma\left(\sum_{s\ge R}|c_\sigma(s)|^2\right)^{1/2}.
\]
The [uniform tail lemma](uniform.md) gives \(\epsilon_R\to0\) even though the relative shapes vary. The absolute contribution of one dyadic interval is at most \(C\min(R/L,L/R)\epsilon_R\). As in Section 4 this sums to \(o(1)\). Hence (3) rules out a gap. Each estimate concerns the single putative state of the full interaction. It does not assume that any pieces separately have gapped ground states.

### Why a hypothesis remains

Take dyadic \(R\ge 8\) and shapes \(\{0,R,r\}\), \(3R/2\le r<2R\). Put a unit transfer between 0 and \(R\) multiplied by a nonconstant neutral diagonal operator at \(r\), with coefficient \(r^{-\alpha}\), and include the adjoint and all translates. The shell assumption holds since each site occurs at most three times per diameter. The only active gap is \(R\). Each of order \(R\) slices carries a single spike of size comparable to \(R^{-\alpha}\). Thus the displayed square sum for this expansion has order \(R^{1-\alpha}\), too large for \(1<\alpha<2\). The variation test fails as well for that expansion since the sum of the suprema already has that order. This is a limitation of the criteria, not an example of an anomalous gapped state.

At the upper endpoint \(\alpha=2\) the square sum test in fact always holds for bounded body order with the indicated symmetry and filling. Bound the sum of square norms by the total absolute mass with selected gap at least \(R\). After including one representative per translation orbit this is at most \(C\sum_{r\ge R}r^{-2}=O(1/R)\) by the shell bound at site zero, using a translate with leftmost site zero. There is no regularity hypothesis in this endpoint conclusion.
