# Scope, sources and attempts to falsify the construction

## What is being tested

The public [PC-2102 question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2102) concerns the output attainable on one fixed entangled mixed input under deterministic product-Kraus channels versus LOCC. One counterexample suffices. The problem allows arbitrary LOCC implementations with that same output, including limits in the specified model.

* [Chitambar and Duan, final page](https://arxiv.org/pdf/0811.3739#page=4) discuss mixed targets for two qubits and for a qubit with a qutrit. Their higher-dimensional example with a pure target has a different scope. [Lin, §III](https://arxiv.org/abs/2402.08166) explicitly raises mixed-to-mixed convertibility for two qubits. Our target has rank four and is outside the subclass where both states are Bell diagonal up to local unitaries.
* [Camacho and de Vicente](https://arxiv.org/abs/2511.08285) use obstructions for separable operations to study fixed-spectrum maximality. Our source and target need not be isospectral and the required SEP conversion exists.
* [Physics Commons contribution index](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), entry 1090, credits Ren Asagiri with a stability estimate at near preservation of concurrence and exact local implementation at zero loss. Comparison is limited to the listed result. The linked GitHub issue and repository were unavailable during this check. No lemma from that manuscript is assumed.
* Our earlier work on [PC-861](https://openrsi.foundation/openrsi-physics/#commons/p/PC-861) uses rigidity at equality on a restricted support. We use the general idea of forcing individual branches by equality. Fixed negativity is absent here, as seen also in the partial-transpose diagnostic. Local filtering has a substantial history, including [Verstraete, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0011111).
* For the LOCC model see [Chitambar et al., §2](https://arxiv.org/abs/1210.4583). The path obstruction is related to [Cohen on local approximation of measurements](https://arxiv.org/abs/1912.02330) and [asymptotic implementation of channels](https://arxiv.org/abs/2310.05362). Section 6 gives a self-contained proof for the effect hull arising from the prescribed single output. The preceding rigidity argument is needed to constrain *every* limiting Kraus distribution.

This comparison is not a claim of worldwide priority.

## Checks on the vulnerable steps

1. The singular branches cannot create a loophole. For a nonzero product map on a positive definite input the output trace is strictly positive. If either determinant vanishes there is strict loss in the integrated trace bound. The Bell witness needs the maximum eigenvalue of the **unfiltered** output and would fail if applied directly to the filtered state.
2. In the Pauli representation it is essential to transpose Bob's $Y$. It is imaginary. The conjugate action of the second unitary then yields row two with the stated sign. [matrices.py](matrices.py) uses complex vectors and operators directly. The smallest eigenvalues after partial transposition are about $-0.2$ and $-0.13720197$. The experiment checks normalization, the two spectra and the rank of the seven differences at each seed. It does not prove the output obstruction.
3. To test for extra rotations we use the condition on the first **column**, while the product effects involve the first two **rows**. The coefficient of the third squared plane error is $1/2$, because the third projector difference is $-2Z$. Omitting this factor leaves an uncancelled term. If $l_2$ were parallel to an allowed first direction, the second direction would not be determined. The strict dot product check rules this out.
4. The last-step test for finite protocols by itself gives no result for infinitely many rounds. The proof uses trace-normalized input effects, so the expectation at a node is exactly an average over its refinements. The good path is selected by a bound on first bad nodes at **any** depth. Its interpolating segments preserve a fixed marginal and their endpoints stay close to the same convex hull. Compactness then excludes convergence, without any uniform bound on the number of rounds or leaves.
5. The qutrit projection can receive leakage from the auxiliary flag. It is important to retain this positive term. Its strictly smaller Bell fraction after filtering eliminates it. The [direct lift check](flag.txt) covers three values of the flag weight. The argument in §7 applies to the entire open interval.

## Second existence check

[crosscheck.py](crosscheck.py) uses exact rational Hamilton products, the center printed in §2 and a rational forward difference matrix $D$ with step $d=10^{-16}$. It does not use the interval code. The following conservative analytic bounds justify this calculation on the radius $\epsilon=10^{-13}$ box.

The quaternion before normalization has norm at least one. For $q\mapsto q/\|q\|$ the first and second coordinate derivatives have norm at most 2 and 6 by differentiating directly. A rotated unit vector has derivative bounds 4 and 20 by the product rule on the two quaternion factors. Each coordinate parameter occurs in only one of the two rotations, so the same bounds 4 and 20 apply to a cross product $l_i$ (the mixed derivative is at most 16). An entry of $l_i l_i^t$ thus has first and second derivative bounds 8 and 72. With $0<r<148$ and $0<s<14$ all second partials of every equation, including differences and weight derivatives, have absolute value below $M=10^5$. The same bound covers the first two equations by the product rule.

For $C=D^{-1}$ the script verifies the inverse exactly, $\|C\|_\infty<30000$ and $\|Cf(b)\|_\infty<\epsilon/4$. The mean value bound
$$
 \sup_q\|I-CJ(q)\|_\infty\le\|C\|_\infty\,6M(6\epsilon+d)<1/4
$$
again yields a contraction. The derivative of any checked seed bilinear form has absolute value at most $9\cdot41\cdot(8\cdot2+2\cdot8)<12000$ per coordinate. This bound also covers the three dot products. It leaves a variation less than $0.01$ across the radius from center, within the strict margins.

Both checks are internal. The official positive-direction Lean target has no proof supplied. Its program reports a missing file. Human verification of the negative answer is requested.
