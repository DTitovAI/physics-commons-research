# Scope, comparison and internal review

## What changes

[PC-90335](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90335), [proposal 3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033), gives three distinct targets. This is a complete proposed affirmative answer to the existence question in (c) and a partial answer to the whole card.

- (a) The posted interval is approximately [0.25, 0.765197]. The proposed interval is [1/3, 1/2].
- (b) At amplitude 1 the lower endpoint remains 0.1450064 to seven decimal places. The upper endpoint goes from about 0.851488 to 0.3950064. At amplitude 2 the recycling lower bound is approximately 0.320876, compared with 0.249665 from the previous protocol. For large amplitude the new liminf and limsup bounds replace 1/4 and 1 by 1/3 and 1/2. No exact rate in (a) or (b) is claimed.
- (c) The input noise is nonzero and the target is a mixed state. Only existence is asked. No assertion about arbitrary pure targets is needed.

## Prior work and dependence

[Ferrari, Lami, Theurer and Plenio](https://arxiv.org/abs/2010.00044) give the conversion framework, a rate converse using relative entropies (Theorem 23) and the one-shot cat protocol (Proposition 48). We retain their bound where it is better. [Yadin et al.](https://arxiv.org/abs/1804.10190), Theorem 2 and Eq. (11), already give the total phase-space fluctuation monotone for pure-state ensembles. Our use isolates each conditional marginal and applies two-copy truncation at a pure target to handle arbitrary trace-norm errors and unrestricted classical supplies.

The passive obstruction is an application of the efficiency and uniform attenuation principles of Berry and Lvovsky, [single-mode paper](https://arxiv.org/abs/1004.2245) and [preservation of loss](https://arxiv.org/abs/1010.6302). We include the conditional proof. The other side is a tensor test with an exact cancellation of the negative part of a signed coherent measure. This does not attribute the loss principle itself to the present work.

The test separates the acceptance on the true inputs from the largest success probability over every free input. Related bookkeeping for the cost of conditioning appears in [PC-4370, submission 3063](https://github.com/OpenRSI-Foundation/physics-commons/issues/3063). The photon test uses Poisson weights in place of a binary coding estimate. The laws, constants and protocols are derived here. A search for asymptotic conversion, photon concentration and recycling also returned [this open question listing](https://qiqc-op.com/problem/op_dc53476a203c535b/) in the search results. We used the project card and the four papers above for the comparisons. No matching complete separation or both improved intervals were found in the searches. Independent priority review is requested.

## Stress tests

1. **Exact repair on all free inputs.** The mass of the negative part can grow exponentially. At equality in the acceptance constraint the repaired measure is the normalized positive part. The script counts all vacuum patterns for up to 80 factors and checks that slightly exceeding the threshold makes the negative-part coefficient negative. The estimate is uniform over amplitudes, so classical correlations between modes cause no change.
2. **Destructive versus nondestructive tests.** Only discarded modes are measured. In the Fock recycle event all remaining taps contain exactly one photon in total. A simultaneous measurement of every tap would destroy it. For cats, treating parity erasure as free would overcount successes. Even projection of a coherent environment with amplitude $d$ has probability $(1+e^{-2|d|^2})/2$, which approaches only one half for large $|d|$. The protocol stores two distinct parity types.
3. **Cat normalizations.** Independently apply the passive splitter matrices to all four coherent terms of each input type. Contract the Gram matrix with each of the three successful or recyclable projectors and evaluate the squared overlap with the required conditional state. [The computation](check.py) uses exact coherent overlap formulas in floating point, with no number truncation. It tests both types from amplitude 0.2 to 5. At small amplitude the recycled yield can be below the earlier bound, hence the maximum in the theorem.
4. **Order of limits.** For fixed amplitude and a chosen rate first choose a finite number of rounds and, in (a), a finite tap number. Then increase the input block size. The rates use a supremum over these protocols. The amplitude limit is taken last.
5. **Rare energetic outputs.** Using an untruncated photon expectation on the approximate output would leave a continuity problem. On two copies of a marginal the difference-port photon count capped at $K$ is bounded independently of the protocol. The trace-norm estimate is applied before removing this cap. The refinement of the classical mixtures prevents classical displacement fluctuations from being charged as input nonclassicality.

The checks and Lean identities concern selected algebra and numerical evaluations only. The operational and limiting claims require mathematical review.
