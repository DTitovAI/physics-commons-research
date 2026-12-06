# Work log and provenance

Denis Titov · 6 December 2026 · [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

## Relation to earlier work

The author withdrew [#266](https://github.com/OpenRSI-Foundation/physics-commons/issues/266) before review. Its [original record](../problem-98-faces/log.md) and [proofs](../problem-98-faces/README.md) are preserved here. We reuse the shared-edge incidence and pair-count coherence inequalities from that issue. This submission adds the $0.615758$ bound and the exact two-vector test for a specified one-parameter family. We submit the three parts together for one review. No separate credit for the earlier version is sought.

The immediate starting point was the [previous all-volume calculation](../problem-98-bridges/README.md) at $0.615710$, which contains the symmetry convention, triplet charging argument and eight-spin estimate. Our earlier [planar-square construction](../problem-98-overlap/README.md), [vertical-star calculation](../problem-98-vertical-star/README.md) and [correlation estimates](../problem-98-correlations/README.md) supply local templates. [Earlier work by another contributor](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) was known. The [input list](arms.py) specifies the exact order used in this calculation.

## Search and checks

* We averaged four of our saved [proposal vectors](input) before rational rounding. The recorded best iterations are 389, 435, 496 and 530. The file names mark the ends of the search windows. The calculation uses the [same freezing procedure](../problem-98-bridges/pin.py) as the previous bound. An initial total lift of $45\cdot10^{-6}$ did not give a verified Gram residual in a block of order 4,719. This failure was inconclusive. With a lift of $72\cdot10^{-6}$ all 16 blocks passed, and the verified residuals paid back $3(218/10^8)D$ in the translated sum. See [initial proof](bulk/proof.json), [rational bounds](results.json) and [numerical diagnostics](scan.log).
* The first [eleven-term combination](coeff.json) passed [four compressed tests](patch.json), then failed on an additional 50,193-dimensional restriction. Its integer witness is [here](fifth.json.gz). A new [combination](six.json) passed six selected tests, covered by [five compressions](six-checks.json) after combining overlapping checks. The first three split the sector with dimers 0 and 10 fixed to singlets into dimensions 50,193, 17,875 and 24,309. Dimer spins at 5 and 9 are conserved. The two remaining tests retain `1234689A` and `0457`. Here `A` is dimer 10. Positivity on these compressions alone does not establish positivity on their linear span. [First search](search-four.log) · [Second search](search-six.log)
* On `01234678A`, fixing 5 and 9 to singlets, the second combination gave a negative rational [expectation](diagnostic.json). The triple correction in the [proof](README.md#a-restricted-obstruction-at-the-target) vanishes on the five successful compressions. Two larger tests require conflicting signs of its coefficient. One stored vector was located at trial coefficient $1/250$. Both exact affine forms were then recomputed at arbitrary coefficient. The proof uses the two vectors in [obstruction.json](obstruction.json), independently of the preliminary positive tests. No physical state on the entire lattice is inferred from a local failure.
* For the consolidated submission we reran `exact.py`, reconstructed both 92,377-dimensional matrices using `obstruction.py`, and regenerated the 32 matrix fingerprints for the two inherited face certificates. We used their saved integer positivity reports and reran the geometry checks on 64 boxes and the negative controls. The [verification record](check_output.txt) distinguishes recomputed factorizations from hash comparisons. We extended `audit.py` to apply the physical charge test directly to a user-supplied fresh report. The mathematical inputs are unchanged.

## Reproduction and implementation

Follow the [main recipe](README.md#reproduction) for the results submitted for review. To check the additional search diagnostics from the same directory, use a separate scratch directory. The optional tests include an order-50,193 factorization and can take substantially longer. The search itself used locally generated caches and a compiled contraction routine. No third-party binary cache is required for these checks.

```sh
set -e
out=$(mktemp -d)
python -B patch.py "$out/four.json"
python -B six.py "$out/six.json"
python -B negative.py
python -B verify_failure.py
python -B obstruction.py
python -B check_reports.py
```

The unpenalized local tests use exact normalized singlet contractions and a fused spin basis. Each compressed integer matrix $A$ in [patch.py](patch.py) is replaced by $\lfloor A/10^6\rfloor-rI$, with entrywise floor and $r$ the maximum number of nonzero entries in any row of $A$. The program checks diagonal dominance of the remainder and integer Gram margins of the smaller matrix. The two-vector obstruction uses the unreduced exact matrices. [Integer forms](negative.py) split the matrix into high and low parts to bound the integer products before the final arbitrary-precision sum.

The separate OpenPhysics-Bench program did not evaluate this refinement. For our earlier explicit representation, [size.py](size.py) counts 751,507 nonzero words in each of 32 images. Even six bytes per word gives 144,289,344 bytes, above the 8,388,608-byte limit. This count applies only to that representation. The public files contain original research data and programs. No restricted problem bundle is included.

## Literature and scope

* [Ueda and Miyahara](https://arxiv.org/abs/cond-mat/9904014) describe three-dimensional extensions with orthogonal dimer ground states. [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) study positive-operator conditions in a generalized model.
* [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) give numerical context for the layered model. [Salou-Smith, Ralko and Jaubert](https://arxiv.org/abs/2507.13877) study a different three-dimensional geometry. No numerical phase boundary from either source is used as a rigorous premise.
* The reviewed sources did not yield the new rational bound or this obstruction for the fixed local combination. The search does not establish priority. We make no assertion about optimality or a full solution at the target.

The research and preparation used autonomous OpenAI Codex (GPT-6), Python, NumPy, SciPy, SymPy, python-flint, Clarabel and C++. The [activity record](trajectory.jsonl) is a redacted reconstruction from saved artifacts and run logs. The [earlier activity record](../problem-98-faces/trajectory.jsonl) covers the two inherited results.
