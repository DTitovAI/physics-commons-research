# Internal review of PC-9505

## Requirement check

| Requirement | Where it enters |
|---|---|
| Any nonempty finite label set, including a single label | Every singleton extends to a facet. One facet means all labels are jointly measurable. |
| Downward-closed family realized exactly | Equation (1) identifies forbidden sets with complete coverage of the facet indices, for arbitrary overlapping facets. |
| One qubit and one fixed assignment | All effects are two-by-two matrices. The same noisy effects are used for every subset. |
| A parent on each allowed product space | The auxiliary POVM followed by independent output rules gives product-indexed effects with the prescribed marginals. |
| No parent for any forbidden set | The score bound applies to every product POVM, including complex effects, and (3) violates it for each forbidden set. |
| General measurements allowed | Every outcome set is finite with its full power-set sigma algebra. The construction is countably additive and fits this class. |

## Attempts to break the proof

* **A label belongs to every facet.** It has only filler outcomes and can be included in every permitted context. A label absent from all facets would contradict the singleton assumption.
* **Several labels request the same pair.** They can share the same parent pair. For a forbidden subset, select exactly one label for each requested pair. This avoids erroneously counting several copies of one ray.
* **One label witnesses many pairs.** Its different outcomes specify disjoint events. Inequality (2) even bounds all subsets of tests irrespective of which can coincide in a joint outcome.
* **Filler outputs require additional mass.** Each unused auxiliary pair supplies one filler pair of the same total weight. Splitting both effects by a fair coin is necessary for the correct marginal when the unused pair consists of different projectors.
* **Noise removes the rank-one support argument.** Equation (2) applies without any rank condition. It certifies incompatibility after noise. For perturbations the joint correction has the right normalization, including for a singleton. Positive-definite noisy parents provide room for both signs.
* **An exponentially small parent eigenvalue might defeat the radius.** The correction is also divided by $q^{s-1}$, so its ratio to the uniform term is bounded by $q s\rho/\delta$ with strict inequality for the actual changes.
* **Small examples cannot establish universality.** The exhaustive tests verify the combinatorics for at most five labels. The proof uses finiteness alone and is independent of the enumeration.

## Reproducibility and limits

The test enumerator starts with the empty set and all singletons, branching over higher cardinalities only when every immediate predecessor is present. This visits every labeled family once. It checks both sides of (1) for every subset, resource counts for allowed sets and the witness assignment for forbidden sets. Through three labels it constructs actual perturbed joint matrices for the nontrivial cases. The geometry and score checks run separately through 32 facets.

The result covers the general finite pattern in Conjecture 4 of [Andrejic and Kunjwal](https://arxiv.org/pdf/2003.00785#page=31). It does not require arbitrary dimension, a global parent for incompatible sets, or a bound on outcomes independent of the family. No external evaluation is reported here.

## Negative control

Take facets $\{a,b\},\{b,c\}$. On $\{a,b\}$ the auxiliary parent has one projective pair and $b$ needs a trivial pair. Deterministically copying its signs into $b$ gives projections of rank one with determinant zero. The required effects are $I/2$, with determinant $1/4$. Splitting the signs is essential. Also, duplicating the same ray in two different measurements permits them to share an atom. This is why the disjointness proof selects only one witness per facet.
