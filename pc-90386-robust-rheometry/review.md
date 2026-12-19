# Dependencies, scope and attempts to disprove the bound

## Input and claim

This is a partial solution of [PC-90386](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90386). I use the formulation of [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/3379) and their [continuum reduction](https://github.com/DelicateNorman/maxwell-shift-resolution/blob/24f5dbac533ea4443ca1a19960b14c2056cead1b/proof.md), including the paired transform and the lower and upper directions of the design criterion. This is an explicit mathematical dependency on a proposed result. The new lower bound concerns every retained half. The extra upper result concerns monotone densities in the reciprocal square-root coordinate and the local caps spelled out in the certificate. The two extreme halves alone give a different game.

Related context includes [reconstructing Stieltjes functions](https://arxiv.org/abs/2101.02775) and [power laws in analytic continuation](https://arxiv.org/abs/1907.13325). These are background comparisons from the abstracts. No result from them is required to identify this design. I found no overlapping answer for this specific game among the public listing and submission texts examined. An independent novelty assessment is requested.

## Checks on the reduction used here

The following are checks of the cited input, not claims of priority for that reduction.

- The change of variable gives $w(16/x)=-w(x)$. In the normalization of §2 of the note, $X(w)=4(3+w)(1+3w)/((3-w)(1-3w))$ and multiplication by $(1-w^2)/(4(3+w)(1+3w)/3)$ sends a single branch to the circle Poisson kernel divided by $4+r$. For rate parameter $r$, the cosine coordinate is $5(r-4)/(3(r+4))$. This verifies both the paired signs and the absence of an unknown unit-mass factor.
- For selected distinct folded coordinates $y_j$, put $P(w)=\prod(w^2-y_j)/(1-w^2y_j)$ and $p=\prod y_j$. Differentiating at $\sqrt{y_j}$ gives inverse derivative $(1-y_j^2)/(2\sqrt{y_j})$ times $\prod_{i\ne j}(1-y_i y_j)/|y_i-y_j|$. Thus an omitted self term is necessary and the budget is $n$ for the selected set even when only half survive. The diameter integral in §§3–4 scales as $1/(p\sqrt{k})$ for $k$ selected points, since $|P(iv)|/p$ is between two Gaussians with exponents proportional to $kv^2$ on that diameter. The constant term of the target there has magnitude bounded below by a fixed multiple of the shift. The derivative remainder contributes only $O(1/(pk))$ times the shift. With the bounded outer contour functional in §3 this gives the needed upper bound on ambiguity from a feasible subdesign.
- In the reverse direction §5 multiplies the interpolant by $w-1/3$ to enforce mass. Its boundary real part can be made uniformly smaller than $1/20$ while prescribing a shift of order $\sqrt{k}p$. The density $1+(4+r)\operatorname{Re} H$ is then positive for every $r\in[1,16]$. In §6 the maximizing subset for $n|T|-\sum_{i<j}L(y_i,y_j)$ obeys both the deletion constraint on selected nodes and the addition constraint on unselected nodes. These directions are essential for the dual upper bound with arbitrary designs.
- Passing to a weak limit of feasible normalized subdesigns uses $\min(L,M)$ with self contribution at most $M/n$, then $M\to\infty$. For the constructive direction the present designs have spacing at least $c/n$ in $y$. The total log contribution from neighbors within distance $d$ is $O(d(1+|\log d|))$ uniformly after the diagonal is omitted. Consequently scaling down a limiting witness by an arbitrarily small fixed fraction permits rounding to actual subsets. Reversing the order of $t$ to order $y$ is harmless. These arguments explain why the continuum estimates have the asserted meaning for the original exponent.

## Failure tests

1. Using just the arcsine probability of the full window with a fixed positive mass violates domination at its ends. The averaging in the proof controls the two layers separately and checks the whole central region by convexity.
2. A naive translation of a window can move the objective in the wrong direction. The matching equation uses the log coordinate with the witness density, which itself moves with the window. Domination by the retained measure does not require a smooth survivor quantile.
3. The lower certificate checks the normalization $+\log4$ in the objective. Reversing this sign fails the target test. The finite grid alone would not certify every translated window. Both the interpolation error and the cap derivative bound are used.
4. A large concentration near a split can defeat a density-based upper argument. The two-arcsine example in [certificate.md](certificate.md) demonstrates a numerical obstruction to relying solely on the two sorted extremes. It cannot certify the value for arbitrary losses. In particular I have no proof of a 0.001 enclosure in the unrestricted problem.

No independent review, formal proof or project checker result is claimed.
