# Internal review of PC-14287

## Statement audit

- The exclusion distance is twice the particle radius. All physical activities are divided by the **exclusion** volume, including when returning from (15).
- The proof selects parameters at each real $R$ above a bound depending on a desired tolerance. Only the phase integer varies discontinuously with $R$. The argument requires continuity in the two rectangle coordinates at fixed $R$.
- Spatially varying activities are auxiliary finite-volume controls. Section 7 sets the entire nonconstant part of the limiting log activity to zero, including its imaginary first harmonic. A mixture with a randomized boundary field would not suffice.
- Different expected counts on a bounded open ball imply different probability measures. Both obey the same conditional specification with every outside exclusion. Invariant phases, a density jump and extremality are stronger requirements outside the question.

## Attempts to break the proof

1. **Large row sums.** Taking absolute values in the forward response before passing to infinite volume gives a bound with a volume factor. At intensity above one this does not give uniform sup norm control. The inverse uses the full alternating cut sum before taking absolute values. In the regrouping, an index later than the retained one cannot cover a smaller still-required cut while missing the rightmost required one. This is what permits telescoping without factorial cost.
2. **Illegal paths after a reset.** The indicator is on the endpoint of each step. A reset at its endpoint leaves that factor in the block to the left. The factors are defined even on paths of zero original weight, so that (8) can still include contributions from other cut patterns. The preceding deletion is open. Closing it would destroy the first-order comparison.
3. **Small densities.** A naive inverse estimate divides by the smallest intensity. In (9) the division is made at the final vertex before integrating, cancelling its own activity. This is also why zero extension between volumes is legitimate by a common positive-floor limit.
4. **Remote boundary influence.** Local convergence uses a derivative bound for the inverse at prescribed density. Using spatial decay for arbitrary fixed-activity boundary conditions here would assume the opposite of the desired effect. The compactness step retains the intensity and verifies the resampling kernels, and never equates a Gibbs law with its one-point function.
5. **Near resonance.** Letting the reference frequency vanish before solving the higher harmonics would destroy the gap. The proof fixes a positive frequency first. A first-mode real sign change alone is insufficient because the height increment is asymmetric. The phase parameter supplies the second equation.

## Reproducible diagnostics

The script compares all cuts, the decreasing-index regrouping and inversion of a finite upper-triangular matrix over integers. In the latter matrix the entry from start $a$ to end $i>a$ is the product of the weights with common start $a$, times the sign of its length. The three methods agree in 240 cases. A separate six-site path check uses exact hard-core covariances and the inverse activity from conditional independence across an empty site. This checks the derivative convention only. For three sample exclusion distances the script integrates the elementary exponential density formula analytically and evaluates the rectangle signs and a finite set of harmonics in floating point. These tests certify neither a finite transition radius nor the infinite-volume theorem. The estimates in the manuscript are the proposed justification.

The most useful independent review would address (6)–(11) and the passage to the spatially constant activity. No priority assessment or independent verification is implied.
