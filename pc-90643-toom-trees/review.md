# Internal review of the partial bound

## Model and comparison

The task in [proposal 4990](https://github.com/OpenRSI-Foundation/physics-commons/issues/4990) and [PC-90643](https://openrsi.foundation/openrsi-physics/commons/p/PC-090643/) has one-sided independent space-time errors and a fresh all-one initialization arbitrarily far back. The comparison is with [Swart, Szabó and Toninelli, Theorem 3](https://arxiv.org/abs/2501.09660), including their parameter estimate near (4.26), and the earlier [Hartarsky and Szabó](https://arxiv.org/abs/2203.16366) bound. The derivation here specializes the three-colour construction in [Swart, Szabó and Toninelli, Section 4](https://arxiv.org/abs/2202.10999), with all graph facts used in the estimate proved directly. No improvement follows just by changing the parameters of the earlier random-contour estimate.

My earlier [Sweep application 5335](https://github.com/OpenRSI-Foundation/physics-commons/issues/5335) used a tree on distinct faults. That counting idea motivated retaining only actual errors here. The pole matchings, length budgets and slot count are different. The [oscillator proposal 4145](https://github.com/OpenRSI-Foundation/physics-commons/issues/4145) and [Sweep proposal 5041](https://github.com/OpenRSI-Foundation/physics-commons/issues/5041) use different models. No solution for this target was identified in the listings and literature checked. This is a limited comparison.

## Attempts at falsification

1. **Reused errors and disconnected certificates.** For the no-error root with two immediate error children, deletion creates two poles at the same position. Pole indices must be kept separate. A child reached by many parents still occurs only once in the selected graph. Tokens may coexist at a site until it is removed. No count of independent errors is inferred from the number of paths. If the endpoint graph splits, taking the component at the initial pole keeps complete matchings, preserving the potential cancellation without introducing extra sites.

2. **A missing sign in the displacement charges.** The increments in each transverse coordinate are asymmetric because the tree is directed towards the matched sink. At $e_s-e_c$ the charges are $(1,1)$ even with zero ordinary lengths. The unused first-step match is needed in (2). At $e_c-e_s$ both charges are zero. A loss of one special match saves three ordinary steps in (1), covering the two possible unit charges. Every tree arrow charges a different noninitial pole. Initial ordinary steps in the matching colour are charged once through the root offset.

3. **Unjustified division by two.** For a displacement in both slots use the larger single weight, keeping at least the weight of the witness. For two distinct children either assignment can be used in the overcount. The weight of a displacement pair is at most the sum of the two products less the product of the pointwise minima. Dividing the resulting symmetric ordered sum by two just forgets the order of two distinct vectors. Diagonal terms may only be added after this comparison. Forgetting paths entirely is legitimate since a tree specifies the errors and the event of these errors is sufficient for the union upper bound.

4. **Finite horizons.** There are only countably many finite trees and every originally counted tree has distinct errors. In particular the one-vertex tree has a genuine root error before relaxation. The estimate on the sum after relaxation is uniform in the depth of the dynamics. The exact slack is positive. Removing the overlap subtraction fails the chosen fixed-point test at $1/613$.

## Checks and limits

[check.py](check.py) uses rational arithmetic to test the supersolution and finite overlap/assignment sums. It tests the local step inequality on 50,421 cases. For the first three layers of possible errors it enumerates 1,024 masks, of which 932 give a bad root. It also constructs 600 deeper examples with a forced error boundary to exercise mergers. These are graph tests, with no inference about the probability from their frequency.

The target $1/100$ is outside this proof. Even the selected parameters give $xL>1$ there. The last section of the proof rules out tuning the two parameters alone by bounding the best possible scalar criterion. A possible further test is to retain the unused matching in a multi-type recursion and check whether short or repeated displacements can be excluded simultaneously at neighbouring vertices. No such global restriction is assumed in the bound.
