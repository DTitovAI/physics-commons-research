# Scope and attempts to break the argument

**Target.** The question asks for a quantitative bound and, if possible, a decision between exponential and slower decay. Formula (1) gives upper and lower exponential bounds for each fixed refresh probability in the specified range. It does not identify a precise asymptotic constant.

**What was already known.** Theorem 1.3 of [Krishnan and Ray](https://arxiv.org/abs/2406.13089) gives qualitative finiteness. The proof uses their measurable-limit Theorem 1.1 under the law assumptions in their Definition 3.1. The same distributional hypotheses are in the task. We need no independence between the limiting matchings. In [PC-1528](https://github.com/OpenRSI-Foundation/physics-commons/issues/7860), finite cuts and alternating paths are used for the periodic limit. Here the second environment differs by independent edge refreshes. The key addition is a deletion estimate that keeps the other environment fixed and bounds the number of possible deleted edges from the output.

**Potential failures checked.**

1. The edge picked on an optimal path is biased. A bound for an independent edge conditioned to be on the path would be unjustified. Fix an edge and colour first, apply the editing kernel to the entire law, and only then majorize the submeasure coming from that part of the partition. The mixed edge law dominates the edited one even though it has a singular diagonal part.
2. Increasing the cost of only the selected dimer could cause a new optimum all along the path. Editing all incident costs at both ends forbids this: the remaining minimizer is exactly the old restriction. A high neighbour could defeat this argument, so eligibility checks every neighbour.
3. The altered path can be empty or can open a cycle. Before the cut the traversal never repeats a vertex. All the old steps strictly before the cut still exist with the same colours, and the required outgoing edge at the cut is absent. The count of possible missing edges follows from the observed terminal vertex, even if different inputs had different lengths.
4. The path can seek exceptional sites. Counting subsets on **all** simple paths before selecting one avoids a conditional-independence error. The two changed monomers are included in the length conversion.
5. At zero refresh probability, the measure comparison and the lower construction both fail. The actual disagreement is then empty. For positive probability the constructed isolated segment has length proportional to the event cost on a logarithmic scale.

**Checks.** The program recomputes finite optima by dynamic programming. The 484 ordered pairs on the chorded cycle are realized by explicit edge costs. The odd-torus tests use exact integer tie breaking on both vertex and edge costs. The discrete domination example checks the measure inequality only. Finite checks do not establish the tail bound in infinite volume.

**Limit of the method.** In a comparison with a single forced origin status and identical costs elsewhere, editing just one environment at a remote edge has no corresponding positive product component. The critical-droplet question is separate.
