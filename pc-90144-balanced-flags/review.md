# Internal review of the channel result

## Scope and previous results

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1784) uses the input dimension for the rank cap. This matches the block formulation in [Ruskai, §2](https://arxiv.org/abs/0708.1902), in particular Conjectures 3–4. We use the proposal's unnormalized Choi convention. [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/2022) gives rank five for three-by-three channels and [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2084) include this in wider rank ranges. We impose a small deviation in place of low rank.

[Kumar and Wolf](https://arxiv.org/abs/2607.23066v1), Theorem 1, provide a general flag test of capacity eight when both parameters are three. Equal traces in the partial trace constraints add the ninth real test. Their Corollary 2 allows unequal weights for arbitrary qutrit channels. Theorem 3 gives nonempty interior, Theorem 7 includes the center as a classical channel. Neither the mere existence of an open set nor a decomposition of the center asserts a whole neighborhood of this particular channel. The center fails their pair-spanning sufficient criterion. We did not find the stated ball in those works or in the Commons comparison. The cohomological input is related to [Basu and Kundu](https://arxiv.org/abs/2103.02500v2), including Proposition 3.3 and the computation for the complex regular representation in §4. We gave the low-degree argument directly.

## Stress tests

* Requiring a fixed invertible derivative on all equations at the center would fail. The trace of a commutator is zero. We use only the traceless derivative, whose adjoint sums both ordered blocks for each pair. At $q=d=3$ the numerical check forms a real matrix with 81 input coordinates and checks rank 16 and smallest positive squared singular value 2. The remaining two real equations are the two independent scalar residuals.
* A single clock and two identities fail because diagonal traceless matrices commute with the clock. In the proof with shift and clock the real Frobenius calculation uses Hermitian differences. Individual non-Hermitian Weyl modes cannot be substituted into the original cross term without taking this step. For $p=2$ two places with positive character are required, explaining the $q\ge4$ condition in that case.
* If only pointwise existence of corrections were known, choosing unrelated solutions could destroy equivariance. The iteration from zero uses the same ball for all rotations. Its constant is strictly below one even at the stated endpoint. The trace-preserving constraint is used for the zero sum of the traceless equations. The sum of all parts is exactly $qJ$ including away from the center. Positive definiteness of $S$ gives rank exactly $d$.
* In the frame bundle the complex Euler degrees are $2j$. The least possibly nonzero positive one is $2(q-q/p)$, strictly above $q-1$ even for $p=2$. The final obstruction is a *real* class of degree $q-1$. These two degrees must be kept separate. The three-output proof also works without this computation.
* A positive radius for one orbit does not imply the derivative stays onto along every line segment all the way to the boundary. No continuation beyond the sufficient bound is asserted.

## Numerical reproduction

Run the standard-library check for the finite-field expansions and arithmetic. For four additional samples use Python 3 with NumPy and SciPy and run

~~~sh
python3 check.py --experiment
~~~

To repeat the separate verifier test, save the [proposal's pinned verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/a45bf1447b1f8688c9db51ea4e966d96c4eb8f49/proposals/audenaert-ruskai-choi-rank/verify.py) as verify.py and append its filename to that command. The script checks the exact source digest before loading it. Tested with NumPy 1.26.4 and SciPy 1.13.1.

Four seeded Hermitian perturbations were projected to zero partial trace and scaled to Frobenius distance 0.024 in $3J-I$. At each rotation the iteration handles the matrix part. A local numerical search illustrates the last scalar step. Each resulting list consisted of three rank-three terms with trace-preserving and averaging residuals below $10^{-10}$. The proposal verifier accepted all four and rejected four repetitions of the input as summands. These are checks of particular decompositions. The existential proof uses no assumption that a local solver works, and the proposal verifier cannot decide the general theorem.
