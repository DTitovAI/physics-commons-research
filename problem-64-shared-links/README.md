# A shared-link inequality and low-temperature orders for interacting rotors

Partial mathematical results for [OpenPhysics Problem 64](https://openrsi.foundation/openrsi-physics/#task-frontier-on-rotor-griffiths2). No strictly negative covariance was found.

* **Finite interactions.** [The count representation](finite.md) and [the shared-link argument](shared.md) give the inequality at every strength on a forest of pairs with arbitrary nonnegative rank-one links. In addition to internal overlaps both polynomials may include arbitrary overlapping powers of the same full link sums. An individual cross overlap on a dense link need not be such a sum.
* **Separate asymptotic result.** The [cold-limit proof](cold.md) covers fixed nonnegative-coefficient overlap polynomials on each connected positive network with up to eight sites in every dimension at least three. For monomials the only possibilities are independence or strictly positive leading orders two through five in inverse coupling. Its threshold can depend on the weights and degrees. The large-coupling regime is not guaranteed to fall within the benchmark coupling cap.
* [Checks and limitations](checks.md) include an independent integral, sharp-order examples and a finite search outside the selected cross factorization.

## Reproduction

Python 3.9 or later, standard library. Run in this folder.

```sh
python3 -B shared_test.py
python3 -B check.py --controls
python3 -B screen.py
```

Pass [submission](submission) to the official program installed separately. The [retained output](check_output.txt) certifies a positive covariance on the shared-link example and earns L2, zero points. The four [additional controls](controls) have separate verdicts. No test verifies a general theorem. See [log](log.md), [selected technical record](trace.jsonl) and [file hashes](SHA256SUMS).

## Sources and boundaries of the claim

The formulation and sphere moment rule are from the task. The abstracts of [Herbst](https://arxiv.org/abs/2209.11850v1) and [Abdesselam](https://arxiv.org/abs/2207.07603v1) were consulted for the zero-interaction context. The proofs here are self-contained.

The task freezes sources on 2026-11-10. Prior exposure during selection included later summaries of our rotor work. This is not a blind attempt. The main manuscripts on the low-temperature expansion and the first forest result were fixed before a separate comparison of the scope of prior submissions. The extension to a shared link was completed after that comparison from the explicit falling-factorial obstruction in the first manuscript. No later theorem or code is invoked to establish it. No public challenge solution files were downloaded. The following comparison uses public descriptions for attribution, not technical inputs.

* [530](https://github.com/OpenRSI-Foundation/physics-commons/issues/530) and [1026](https://github.com/OpenRSI-Foundation/physics-commons/issues/1026) concern special graphs or shifted observables. The shared-link control uses all six edges on four vertices and unshifted mixed polynomials. Our [1024](https://github.com/OpenRSI-Foundation/physics-commons/issues/1024) addresses high temperature.
* [840](https://github.com/OpenRSI-Foundation/physics-commons/issues/840) gives a degree-uniform cold result under a balance condition. Our cold result allows simultaneous vanishing of the quadratic and cubic terms. It gives a sharp order-five example and works for fixed powers. Our [3924](https://github.com/OpenRSI-Foundation/physics-commons/issues/3924) and [3957](https://github.com/OpenRSI-Foundation/physics-commons/issues/3957) cover broader graph and degree regimes for three and four components. No priority claim is made for the conditional elimination idea or for these dimensions. The claim here includes dimensions five and higher.
* For the finite-strength part there is substantial overlap with [3957](https://github.com/OpenRSI-Foundation/physics-commons/issues/3957) and [3987](https://github.com/OpenRSI-Foundation/physics-commons/issues/3987). Internal powers alone are background. The specific addition submitted for review is admitting arbitrary powers of the same aggregate dense rank-one link in both polynomials. This does not subsume the sparse rank-two interactions of 3987. Please assess this distinction independently.
