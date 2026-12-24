# Scope, prior work and checks

## Limits of the partial result

For $0<x=r/L<1$ and positive moments the fixed-reference slope gap is at most $\log(N+1)/|\log x|$. This estimates the loss in the bracket only. No cheaper evaluation of the interval costs, verification of the terminal survival, residence and visibility conditions for a turbulent carrier, or independent prediction of its exponent is supplied.

The direct costs $A_i=\mathbb E[I_i^2]$ require no Markov restart. With $N=0$ the bracket gives the original fourth moment identically. For the stopped zero mode and $A_i=\mathbb E_{\rm init}K_i g_i$ the strong Markov hypothesis (H) concerns the normalized signed distribution and a sufficient reversed carrier state or history at exit times. Replaying a sampled path tests mass rescaling. It cannot verify a conditional law over future paths.

## Baseline and proposed difference

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9262) asks for a relation to the carrier dynamics. [The shell-model connection](https://arxiv.org/abs/2402.04198), [the two-dimensional inverse-cascade scalar measurements](https://arxiv.org/abs/2504.11616) and [the perturbative multiplier calculation](https://arxiv.org/abs/2605.26359) provide complementary baselines. In particular a finite-memory kernel inferred from measured scalar multipliers already provides an approach to exponents. The present calculation takes a carrier and prescribed source covariance as inputs, with no measured scalar multipliers.

Neither the use of backward trajectories nor exit operators is claimed as new. Compare [Lagrangian Monte Carlo](https://arxiv.org/abs/cond-mat/9803190), [shape dynamics](https://arxiv.org/abs/nlin/0001067), [the review of particles and fields](https://arxiv.org/abs/cond-mat/0105199), [statistically preserved structures](https://arxiv.org/abs/nlin/0107016) and [inverse-cascade intermittency](https://arxiv.org/abs/chao-dyn/9909038). The proposed contribution is the particular positive decomposition for a normalized **signed** conditional law, its fourth-power entrance weights and the quantitative comparison (3)–(4) including nonexit, plus a sufficient terminal-exponent test. The comparison concerns fixed-reference slopes, conditional on knowing the interval costs. It is not a method for obtaining precise local slopes from a few scale steps.

The checked intake texts and Commons listings did not yield an earlier submission for this problem. These checks do not establish priority over all literature.

## Falsification and limiting cases

1. Keeping only a pair separation does not in general specify the next transition. The signed cloud can also project to zero on every source mode at a geometric exit. The last test in Section 3 therefore includes a separate terminal visibility condition.
2. A finite-time cutoff cannot be silently identified with a stationary solution. Formula (2) controls the omitted time in the continuum at a given positive diffusivity. The short discrete experiment below uses zero initial scalar. No stationary error bar is assigned to it.
3. If the carrier is held fixed across an interval boundary, rescaling the signed measure is harmless only with the mass factor. The variance cost after restart carries its square and its square moment carries its fourth power. The shear counterexample in Section 4 independently gives a limiting fourth moment ratio of 17/32 upon resampling the sign.
4. Replacing the local costs by their averages before squaring loses carrier fluctuations. With no hits, only the initial cost is left and the lower and middle bounds coincide. Perfectly correlated equal costs attain the factor equal to the number of intervals. The mere existence of the bracket does not imply scale invariance.

## Finite checks

A second pass restarts each individual dipole at its actual threshold crossings. Each new cost is computed with the normalized signed measure. The program compares the resulting squared cost times the fourth power of the entrance mass with the directly accumulated squared cost in that bin, including skipped bins.

Run [check.py](check.py) with Python 3 and NumPy. See the recorded output in the packet. The program uses a periodic vorticity truncation at two resolutions, a two-stage explicit deterministic step, viscosity 0.0016, drag 0.10, band-limited random kicks on wavenumbers 8 to 10 (kick energy 0.08 times the time step), and a circular cutoff below one third of the grid size. The time step is 0.015. The average nonlinear input to modes of length at most 5 over the final 1200 of 3400 steps is positive on these two runs. The input is an instantaneous nonlinear energy rate and is not the total change in low-mode energy.

A separate monotone cell scheme uses the stream function at corners, molecular diffusivity 0.003, and upwind numerical diffusion. It adds independent centered Gaussian source amplitudes at the end of each step on the four profiles sine and cosine in each coordinate, each with variance equal to the time step. For the final 360 steps, use twelve dipoles for each of three axis separations. The lowest value of a monotone coefficient, row and column sums, signed mass, a one-step duality identity and the full variance contraction through 32 steps are checked. The first-exit bins use the source projection of the normalized cloud with thresholds 0.35, 0.70 and 1.40. The script compares the direct square moment with the lower and middle bounds and repeats the integral after a restart at step 120. A different 240-step carrier segment gives a history-swap control. This is a comparison of two histories, not a statistical estimate of the bias of an independent-resampling scheme.

These simulations check the finite algebra and include transfer toward low modes. They do not resolve an asymptotic cascade overlap, identify the stationary exponent, establish a Reynolds-number limit or check the hypotheses of the terminal reduction. Different numerical libraries can change a trajectory. The portable checks use inequalities and identities rather than reference trajectory values.

A general calculation for correlated or non-Gaussian scalar forcing, a reduction to a small fixed tracer state, and a numerical or analytic value of the turbulent exponent remain open here.
