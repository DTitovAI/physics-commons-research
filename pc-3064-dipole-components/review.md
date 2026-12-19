# Scope, provenance and attempts to break the proof

## Prior results

* [Moudgalya, Bernevig and Regnault](https://arxiv.org/abs/2109.00548), especially Section 6.2.4, give the broader context of fragmentation and higher-dimensional constraints. [Chattopadhyay et al.](https://arxiv.org/abs/2208.13800) treat quantum drums with more restrictive dynamics. Their strong fragmentation does not contradict the all-moves square benchmark.
* [Classen-Howes, Senese and Prakash](https://arxiv.org/abs/2408.10321) give the strict low-density result, the extended-state spreading picture and a numerical study at the transition. We use their threshold and the idea of comparing by outward spreading. The integer minimum is used to bound **every** critical component without identifying the maximizing extended state. The proof does not establish a critical power law.
* [Jing-Hong Han, PC-3768, issue 463](https://github.com/OpenRSI-Foundation/physics-commons/issues/463) supplies the entire weak open interval on the chain. See the [specific theorem and conventions](https://github.com/youn34756-ship-it/PC-003768/blob/a9f408e2a8a7cd560e0acbfbacd84e4017a13919/submission/Solution.lean). The present argument relies on that result for this interval and the associated entropy equality. The critical obstruction and square proof do not depend on it.
* The nested-square and integer-correction principle is adapted from my [PC-6508 contribution, issue 2319](https://github.com/OpenRSI-Foundation/physics-commons/issues/2319), itself building on [Han, issue 460](https://github.com/OpenRSI-Foundation/physics-commons/issues/460). Here two exact moments have to be retained and the corrections must be implemented by a path of legal moves. The tile interfaces and conditional growth argument do that work.

The proposed contributions are a critical bound including arbitrary centered dipole tilts, an entropy formula and finite algebraic test, and a weak-fragmentation theorem for the square with the full block rule. The comparison is specific to these results. It cannot certify priority.

## Internal checks

1. An endpoint minimum with a deterministic value would spoil the critical argument. In the bounded-tilt case fluctuations win against quadratic drift near zero. In the large-tilt case a moving integer test places the deterministic minimum strictly inside. The second argument centers at the discrete deterministic minimum. Replacing it by the leading polynomial can give the wrong fluctuation scale.
2. At a limiting critical density an approach from higher density can give fraction one. The conclusion at fixed critical filling explicitly allows bounded integer rounding. It is not an assertion for every approach from inside the open weak interval.
3. A large number of internally mobile tiles does not imply a single large component. The two-step normal transfer must reach the selected intermediate component on **each** side. The finite program checks this, tests both orientations without assuming transposition respects tie breaking, and tests ordered pairs of boundary sites, including partial contacts with a corner.
4. An induction connecting only a positive fraction from one seed would not prove convergence to one. Pairwise intersections use fixed local events of positive probability before the tail cutoff is taken large. The common terminal sector and local limit estimate are essential.

Please independently check the critical conditional limit, the tile interface enumeration, and the induction in which both the old and new prefix totals must stay feasible. The small chain checks exercise the invariant against actual alternative edges. They do not prove a thermodynamic assertion. No independent review of this submission or Lean verification of its new results is claimed.
