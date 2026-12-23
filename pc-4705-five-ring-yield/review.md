# PC-4705 · Internal checks and comparison

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004705/) · [Derivation](proof.md) · [Check program](check.py) · [Output](checks.txt)

## Attempted counterexamples

1. Replace the conventional synthesis with a symmetry-preserving device. The port-on-a-leaf fork has a compact zero state even under hopping disorder. Its large single weight gives an upper bound below 43.0%. The other matched resonant tree fed at a leaf has a second outer amplitude. It gives the less restrictive upper bound below 46.3%. Section 2 explains exhaustiveness within the specified resonant class. The two physical sites of the same color need not both be adjacent to the port.
2. Shift every resonance together while keeping the couplings nominal. This makes all transfer curves translate identically. It falsifies any distribution-free strict comparison. Common-mode tracking and additional active calibration lie outside the yield claim.
3. A single ring is competitive if the specification is reduced to carrier throughput. Its first-order transfer lacks the four prescribed stop features. Matching the entire transfer, including phase, prevents this shortcut. The proof checks stop frequencies in the fabricated devices too. The stop bound is uniform, not a conditional average over devices that reach the carrier target.
4. Applying a symmetry-only argument to diagonal errors would fail. The exact isolated resonance can move. Here the small parameter is the ratio of the complex side diagonal norm to the side spectral gap. The cubic tail uses this gap and the end vectors. It is not an expansion in the loss of the loaded central pole.
5. Conditioning on detunings or couplings cannot silently change the uniform law of the remaining variable. Independence is essential. Equal nominal transfer implies equal closed spectra here because all four nonzero side poles are visible. Generic nonminimal or multiport devices need not have this property.

## Checks

The rational arithmetic proves the displayed scalar inequalities conditional on the derivations. Separately the code constructs the four matrices, checks their nominal transfer on a grid, common shifts and all 512 endpoint choices per model, and uses 60,000 seeded draws per layout. It inverts the loaded matrices directly at the carrier and the four stop frequencies. The endpoint and sample calculations alone would not certify the continuum. The simulated pass fractions are illustrative. Threshold inequalities use rational numbers, including the bounds on the stop resolvent.

## Scope relative to prior work

[QingyunQian #3052](https://github.com/OpenRSI-Foundation/physics-commons/issues/3052) already provided a matched five-ring SSH/star construction and reported 16/16 versus 6/16 above a 95% carrier target for discrete hopping disorder. Its added resonance-offset comparison reported little separation between the five-ring alternatives. The new comparison changes the design, loss, target and distribution. No direct numerical improvement on that same experiment is claimed. The result here is an explicit yield separation with both independent frequency and gap errors, a classified resonant control family including an exactly pinned fork, and four guaranteed rejections.

The [ring review](https://arxiv.org/abs/2007.11807) and [frequency synthesis tutorial](https://arxiv.org/abs/2105.04069) give context. The [theta cavity](https://arxiv.org/abs/2607.09915) and [synthetic SSH characterization](https://arxiv.org/abs/2609.21440) address other device and topology tests. The search by problem and related terms found no other direct intake submission at the comparison time. This is a proposed answer to the existential design question within the stated standard model. It does not compare against every detuned design or assign the gain exclusively to a topological index. Independent verification is still needed.
