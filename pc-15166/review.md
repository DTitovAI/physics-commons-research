# Internal checks and limits

## Questions for a specialist

The quantifiers are every admissible profile and every finite rearrangement of the packed disks. The covering theorem is restricted to minimum order at least 13. The diagram is for the final configuration. It need not remain trivalent or have the old adjacencies. The effort to reach the whole question stops at the covering comparison. The tests below are internal.

**Remote foot and splitting.** From (7), at fixed $s$ the derivatives in $h$ are
$$
 \frac{d\xi}{dh}=\frac{\sinh s}{\sinh^2s+\cosh^2s\,\sinh^2h},\qquad
 \frac{d\delta}{dh}=\frac{\sinh s\cosh s\cosh h}{\sinh^2s+\cosh^2s\,\sinh^2h}.
$$
Their ratio gives the factor in (10). With an outside foot we use only the difference of the endpoint angles. On an abstract diagonal this difference is exactly zero. The positive copy still has the full angular deduction from its partner. Omitting that deduction in (11) could spuriously prove strictness. At a fan ear two real sides guarantee a strictly positive retained amount on at least one side. At an interior fan triangle this need not hold, and nonpositivity suffices there.

**An almost repeated order.** In the strict comparison for $011,022$ the derivative of the target is set to zero with respect to the vertex parameter. This lets the substitution be measured by a divided difference in the angular argument. The second-order comparison has a factor $(v_I-U)^2$. It is removed only when the replaced and replacing orders differ. The repeated case is handled by equality for that multiset. Keeping the uncorrected stationary weights fails at $(4,6,24)$ in the all-middle comparison. The optional [stress test](stress.py) detects the failure of certification and reruns the successful proof with a different partition, grid scale and parameter cutoff. An unsuccessful upper bound alone would not refute solidity.

**A second arithmetic implementation.** [crosscheck.py](crosscheck.py) uses Arb balls, brackets the common half length via the original angle sum, derives inradii from the half-length tangent and solves the linear weight constraint from two residual evaluations. It brackets the negative-end cutoffs by direct angle comparisons and enumerates receiving positions by bit masks. For 328 fixed profiles it also checks the continuous vertex parameter, with a different final cutoff. The 2,700 strict contact comparisons include orders $10^6$ and $10^6+2$. This is a separate implementation of selected checks, with no import from the main certificate. The proof over all orders depends on [check.py](check.py).

**Covering losses.** A missing cell contributes $-Q_n(n)+D(n-6)$ after Euler accounting. Counting it as a small cell of zero area while retaining its sides would give a different estimate. The order-13 proof counts only actual sides of a simple planar dual graph. At a vertex with two marked cells and one unmarked cell the two boundary ends count as one unit together. The $0.000020$ loss is used only once there. At higher degree the loss scales with degree. A vertex with three marked faces has no required payment.

**Why this boundary test stops.** Consider $(12,12,100000)$, use the same tangent price $D$ at the large order, and mark 12-gon sites of final side count at least 13. A 13-sided small cell has positive allowance per corner
$$
 [Q_{12}(13)-Q_{12}(12)-D]/13>0.00009 .
$$
For a mixed triple with two such corners set each to $\eta=\arctan(C_{12}\tan(\pi/13))$ and the third, on an unchanged small type, to $H-2\eta$. This satisfies the vertex angle sum. The two marked losses vanish and the third loss is below $0.00008$ by [crosscheck.py](crosscheck.py). In particular a uniform loss per boundary unit at least $13(0.00009)/(13-6)$ cannot follow from this local test alone. The triple is an angle assignment. Realizability by a covering is not inferred. A further step would need constraints linking losses across adjacent corners or sides. The example does not show that the covering threshold is sharp.

## Reproduction

Run `python3 -I -B check.py`. Optionally run `python3 -I -B stress.py` from this directory with a standard interpreter. The latter reads the local certificate as text and runs two variants in memory. Run `python3 -I -B crosscheck.py` in a separate environment with python-flint 0.9.0. No network access is needed by these programs.

