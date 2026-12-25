# Internal check of scope and failure modes

**What the question requests.** The covariance is uniform in the pair of elements and the torus, with the separation and size conditions in (7). The law is fixed and the normal rate (12) is explicit in that law. Neither bound is claimed sharp. The covariance proof is unconditional over the random environment. Neither a spatial mixing bound for arbitrary boundary data nor a convergence rate uniform over all densities is needed or established.

**Path selection.** An edge is tested only when used by the full optimum and not by the cut optimum. Under these two constraints its cost does not affect either optimizer. For pairs whose constrained comparison is not a path at this edge, no near test can occur there in the actual comparison. Blocks are aligned using a fixed endpoint order, never a cost-dependent ranking. Each edge can therefore pay at most one near probability per level. In bounding the exceptional paths, the union bound is for *all* fixed simple segments in the common graph, before selecting the random ones.

**Bookkeeping.** On a length-$4c$ block there are $2c$ middle cuts, each with a whole quarter on each side. A far cut charges the opposite extreme quarter from the winning maximum. The sum of charges on all blocks is at most twice the number of index/level pairs with a loss exceeding the tolerance. A path may have only a cut-problem edge, so counting $2T$ without the boundary term in (1) would be wrong. In (8) a changed edge may itself have been deleted, but its two endpoints change partners and are already counted.

**Resampling test.** Consider the two functions $\min(t,1/4)$ and $\min(t,3/4)$. Their slopes agree near both 0 and 1 but the difference changes by $1/2$ between these inputs. Thus an estimate based on occupation discrepancies just at the two samples is unsafe. For a variable with density $p$, there is also a direct variance identity for the one-coordinate difference $f$:
$$
 \operatorname{Var}(f(X))=\int_{s<t}(f(t)-f(s))^2 p(s)p(t)\,ds\,dt.
$$
Inserting the integral of the derivative and using Cauchy–Schwarz gives the same weight $h$ in (9), with no factor of two. The script checks the upper bound by exact integration for 561 threshold pairs under uniform inputs. This bounded-support test concerns the resampling lemma only.

**Limit and normalization.** The proof allows high density near a finite endpoint and arbitrarily small positive density in the tails. The loss integral in (9) is retained to avoid assuming that the ratio $h/p$ is bounded. Replacing $p$ by a density with a gap could leave positive mass of $h$ in the gap. The argument would then not imply the same normal bound. In the block replacement the two means are subtracted separately. A deterministic estimate on the uncentered boundary cost alone would not be small enough. The projection bound applies to each variance, including after deletion. All standardizations are by standard deviations.

The computations test the window lemma, the one-coordinate integral, the fourth-moment recursion, the exceptional-path union bound, partition sizes and the smoothing polynomial. The asymptotic statements require the proof. There is no external verification in this package.
