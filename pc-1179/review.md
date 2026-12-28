# Internal audit of the claim

**Revised scope.** Partial result for independent zero-or-one entries with probability $\mu/M$. In the dense source regime both the limiting law and the question of when $S^*/M$ exceeds one half remain open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10611#issuecomment-8133522686).

I have narrowed the claim to the sparse 0/1 law with probability $\mu/M$. Section 7 shows why the empty-input event vanishes in the cited dense regime. I leave its packing limit and half threshold open.

This file records attempts to disprove the separation in [Theorem 1](proof.md), including a check of the stronger statement about persistence. These checks were performed within the same research effort.

## What could invalidate the negative answer?

1. **An empty input might be inadmissible.** The matrix law in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001179/) includes all entries in the supplied column. Positive initial coordinates do not impose positive limiting coordinates. The solution with no user relaxes to a stable boundary equilibrium. The second balance in Section 2 explicitly controls transient recycling and loss from every other coordinate.
2. **One user alone might be too little.** The number of input users may be one even in a very large system. But its growth inequality bounds the entire supplied concentration. At a steady limit the supply equation therefore leaves order $M$ for input uptake. This is a flux statement. It requires no initial lower bound on the mass of that row.
3. **High maintenance could eliminate all forced rows.** A one-column witness fails this test for general marks. The proof chooses a potentially large integer $k$ before sending $M$ to infinity. Its limiting probability can be extremely small, but stays positive. A uniform numerical lower bound across all model parameters is not claimed.
4. **The favorable group may change.** Both counts concentrate simultaneously. At $r=0$ select the first group and exclude column zero. At $r=1$ select the second. No minimum over both leakage coefficients is used in Theorem 1.
5. **Missing an independence factor.** For a fixed private row the probability of an empty input conditional on that star is $(1-p)^{S-1}$, not $(1-p)^S$. The proof uses intersections with high-probability events. [Exact enumeration](check.py) also tests the difference and fails if the exponent correction in the two-star formula is omitted in the nondegenerate cases.
6. **Competing users of a qualifying column.** The definition in (11) allows multiple users, all of degree one. Their ratios decay exponentially relative to the least-cost user. No such selection is assumed on a column that has even one multi-column user.
7. **Dependence between system sizes.** The proof rules out convergence to a constant using only the two marginal masses. For random limits it checks two natural couplings. An arbitrary joint distribution across sizes was not part of the model.
8. **Conditioning.** Conditioning on nonzero input degree is a genuine modification. It removes the extinction mass. The proof gives a positive lower bound after that conditioning but does not determine an exact positive conditional limit. Restricting to the stated regime of relaxation preserves the original two alternatives.

## Separate check of the most delicate implication

There is another route to the persistent-row estimate. On late intervals $[s,t]$ with $A\ge H$, use $U_0=A R_0$ and integrate the input equation in (3). Equation (4) gives eventually $V\le 2M\kappa/\omega$, whence

$$
(1+\omega/H)\int_s^t U_0\,du
\ge M\kappa(t-s)-2M\kappa/\omega.
$$

While the relevant row stays small so that $L\le\delta$, its resource sum satisfies
$Y'\ge kh U_0/M-(\omega+\delta)Y$.
Also $Y(t)\le V(t)\le 2M\kappa/\omega$. Integration gives

$$
\log\frac{N(t)}{N(s)}
\ge \left(\frac{\eta kh\kappa}{(1+\omega/H)(\omega+\delta)}-b\right)(t-s)
-\frac{\eta}{\omega+\delta}
\left(\frac{2kh\kappa}{(1+\omega/H)\omega}+\frac{2M\kappa}{\omega}\right).
$$

By (6) the drift is positive for large $H$ and small $\delta$. The loss term is fixed at each size, so a late excursion below $\delta/2$ has a strictly positive floor and cannot last forever. This alternative establishes persistence, but its floor deteriorates with size. The auxiliary scalar in (7) gives the stronger uniform floor.

## Checks and scope of the examples

- [check.py](check.py) enumerates four complete sample spaces of small Bernoulli matrices, totalling 139264 weighted configurations. It uses exact rational weights, tests both joint probabilities, and includes cases where a second star cannot fit.
- [crosscheck.py](crosscheck.py) checks the two example ranges, the explicit persistent-row floor and the limiting probability decimals by rational Taylor bounds. Removing the factor two in per-group supply breaks the selected persistence certificate. The scripts test calculations in the proof. They do not infer limits by simulating finite trajectories.
- The brackets $r<1/32$ and $r>1/4$ up to $1/2$ answer an additional comparison of probabilities. They are not asserted to be sharp. Both estimates use one parameter choice. The absence of a deterministic limiting fraction is proved for every fixed admissible choice.
- The [related PC-830 result](https://github.com/OpenRSI-Foundation/physics-commons/issues/213) concerns a different Gaussian-disorder target. The two source papers and their relation to the matrix scaling are discussed in Section 7. No matching PC-1179 submission was found in the public texts checked. This is a limited comparison and gives no guarantee of literature priority.
