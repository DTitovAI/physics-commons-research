# Internal review and replication

This is an internal mathematical check. The two numerical implementations were written in the same research session. There has been no external validation of these arguments here.

## What could break the conclusions

1. **Biased coloring of an infinite cluster.** The finite odds formula does not assign the color of an infinite component. Section 2 first proves the minority exclusion by comparing a cube with its empty-buffer term. An entire boundary component may have volume order. Counting its points in the exponent of the odds, and counting only the number of choices of components in the boundary penalty, is essential. At equal activities the volume penalty disappears. The proof gives no conclusion there.
2. **A pointwise infinite weight.** On the larger blue set one has only finite components almost surely. In a test cube replace $A^{|C|}-A$ by its minimum with $L$ before using order, then take the increasing limit. Re-expanding its expectation gives the finite red density less $A$ times the blue density. Reversing the blue order reverses (1) incorrectly.
3. **Nonstationary Gibbs states.** Stationarity is used for the two extremal laws. The area-marginal order and Poisson reconstruction then give the result for the entire specification. No claim about arbitrary boundary conditions converging at a uniform rate is needed.
4. **Poisson thinning.** The actual blue process depends on red. A lower Poisson subprocess of blue is coupled first, independently of the red *candidate* process. Equation (5) compares connection probabilities. It makes no point-process domination claim by the reduced red intensity. The pivotal count bound holds for every configuration, including a path consisting of a single vertex. In a ball, both parity classes are needed. Along the comparison curve, the final candidate intensity is $z$ and the initial one is smaller.
5. **Two samples.** An alternating component does not switch the species of any particle. Only the sample labels switch. Conditioning inside a finite window makes the two products equal even for different exterior conditions. Components reaching the exterior are excluded until the exhaustion. Infinite components would prevent this step.
6. **Dependence during exploration.** The blue marks are independent given the full uncolored geometry, not given the chosen blue path. Sum over deterministic simple chordless paths before taking expectations. A chord in the auxiliary graph between two blue vertices would shorten their blue path. At a singleton the chosen predecessor point excludes a disk of radius two even if the predecessor contains many points. Each outgoing edge uses a nearest representative, so its geometric and recursion weights agree.

## Two exact checks of the planar bound

Run the two programs separately with stock Python 3. The first uses rational bounds on cosines and maximizes the weight of the remaining suffix of a list. The second bounds squared half-angle sines and propagates attained prefix weights in increasing order of the earliest available tick. When ticks tie, the number of available choices at that tick strictly decreases. Both programs discretize a relaxation, so impossible lists can inflate the bound but cannot exclude a physical configuration.

For the second derivation, in units of $1/12$, two radii $i,j$ have squared distance $(i-j)^2+ij\cdot4\sin^2(\delta/2)$. The squared distance to the predecessor on the negative axis is $(i+j)^2-ij\cdot4\sin^2(\phi/2)$. Thus the gap numerator is $144-(i-j)^2$ and the cap numerator is $(i+j)^2-576$. The initial forward implementation used the supplementary angle for the cap. Its decreasing row bounds failed the equality assertion. After the sign and axis correction, all twelve bounds match. See [backward result](checks.txt), [forward result](stress_output.txt) and the selected development events.

The smallest singleton slack $25w_i-2H_i$ is 19. For the larger components, the upper ratio at size two is $46\cdot161/(126(1+(23/2)^2))<1$. Hence no appeal to extinction at a critical branching parameter is necessary.

## Limits of verification

The registered checker requires a formal proof of the full off-diagonal statement. It returned [missing submission/Solution.lean](check_output.txt). The partial results are submitted for mathematical review. Neither program verifies the Gibbs arguments, rules out a transition throughout the remaining region, or establishes priority.
