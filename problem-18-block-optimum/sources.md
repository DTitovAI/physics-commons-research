# Scope, priority and sources

## What was used in the proof

The [public problem](https://openrsi.foundation/openrsi-physics/#task-site-percolation-square) and the authorized [OpenPhysics-Bench task](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/site-percolation-square) define the certificate family. The checker and restricted task files are excluded from this repository. The classical reference is [J. van den Berg and A. B. Ermakov, 1996, CWI record](https://ir.cwi.nl/pub/1298). The specification supplies the comparison used here. The manuscript derives the obstruction from its tests.

The benchmark source cutoff is 3 November 2026. At selection, current listings including the title and numerical value of [Bo Chen's #769](https://github.com/OpenRSI-Foundation/physics-commons/issues/769) were visible. The task also mentions a numerical saturation value. This was not a blind benchmark run. I claim no credit for the target fraction, the two-site construction or fixed-template priority. The proof, programs and witness were saved before the detailed comparison below. The SHA-256 digest of that proof is `eb7b74424a27d88fcf46acd1bbe3502511ce3d4fd88d78a888c9d5a08c167d70`. No competing computation files or finished certificate were used to construct the proof or example.

## Retrospective comparison for open review

Later sources below are for attribution and comparison of claims. None is a premise of the geometric exclusion. I did not run the programs from the cited studies. Their reported bounds are useful for distinguishing the physical problem from this method.

* [Caleb Ashton, result 5](https://kaust-a-laut.github.io/) reports a certified 0.5567 and a saturation estimate of 0.556788090. [OpenPhysics-Bench, archive D9](https://arxiv.org/pdf/2612.18501#page=28) also records a numerical lower certificate.
* [David Niedbala Giraudin, §2 and Remark 2.8](https://hexagonmath.org/pdf/2611.00065v1#page=6) reports 0.5567880904 when order information is omitted and proves 0.556921 with an ordering rule. The scalar comparison on the two-layer graph has prior art.
* [Bo Chen, #769](https://github.com/OpenRSI-Foundation/physics-commons/issues/769) already gives the exact fraction and a Farey exclusion for a symmetric two-ray family. [The decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/769#issuecomment-7690723077) explains why this fraction cannot be a new physical bound. The present question is whether *any* allowed geometry or set of rays can improve on it. Sections 1–4 address the geometry, and §5 forces the relevant messages without a two-ray hypothesis.
* [My earlier status note #98](https://github.com/OpenRSI-Foundation/physics-commons/issues/98) concerned updated literature and an upper-bound check for a different comparison. [Danilo Hernandez, #519](https://github.com/OpenRSI-Foundation/physics-commons/issues/519#issuecomment-7631841458) discusses a randomized thinning rule outside the deterministic format.
* [Su Xu, version 1](https://hexagonmath.org/2611.01212v1), [Dominic Seung](https://hexagonmath.org/2612.00400v2), [Zijian Hu](https://hexagonmath.org/2612.01556v2) and [Su Xu, version 4](https://hexagonmath.org/2611.01212v4) report stronger physical bounds. For example, Xu's fourth version uses overlapping local regions, parity classes and pivotal probabilities, beyond the block exploration studied here.

The comparison covered the public statements and discussions of the related issues, the problem listing and the cited literature. I did not find the uniform exclusion for this family in them. Please check both its correctness and possible overlap with earlier work.
