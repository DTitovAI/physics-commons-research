Partial result beyond [4761](https://github.com/OpenRSI-Foundation/physics-commons/issues/4761). The hard cases include parallel core edges, a root with only one child, and a single chord covering two leaves. A product of the unsquared coverage probabilities would fail in the latter case. The square roots fix this. The finite table uses rational arithmetic. The bounded-degree argument includes arbitrary finite size and nonuniform lengths. No claim about all graphs of degree 10 is made.

[General chromatic bounds](https://arxiv.org/abs/2505.04366) · [Series-parallel comparison](https://arxiv.org/abs/2204.10038).

## Further check of the component argument

[Second argument](depth.md). A second root edge can exempt a vertex from a discovery test. Counting exempt vertices separately ensures that the first discovery edge is never spent twice. Conditioning must stop at the first success. Exposing the other successes together would invalidate the deferred tests. A degree-four vertex with three residual parallel edges requires its own two-vertex flow sum. At the other reduced roots of degree three the bound is at most 853760/2893401, below 3/10. For degree three and length two the sufficient geometric inequality fails. The proof does not exclude this case. [Diagnostics](audit.txt) cover 4,678 small supports and 46,314 root and order choices.
