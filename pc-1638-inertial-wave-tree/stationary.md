# Stationary transfer with a vanishing extra force budget

Keep the parameters and notation of [the main theorem](proof.md), including the freedom to choose the two sinks. There is a different order of limits that removes the time horizon. For every fixed sufficiently small $\eta$, every $\epsilon>0$ and fixed $r\ge0$, one can realize (9) for **all real times** if a prescribed additional force $R$ is allowed. It satisfies, uniformly in time,
$$
 \|R\|_{H^r_x}<\epsilon,\qquad
             \sum_k |\widehat W_k|\,|\widehat R_k|<\epsilon .        \tag{13}
$$
Integration is volume-normalized. The second inequality bounds absolute work separately from amplitude, even when the prepared kinetic energy is large. The extra force can include the root and is a finite Fourier sum designed along with the solution. Both fields are given explicitly. We make no claim of attracting this solution from general data.

Freeze the amplitudes at the reference values in [the tree](tree.md), without damping the unfinished tips. Form $V$ and $W$ by the same finite prescriptions as in (10), now with constant slow coefficients. Define
$$
       R=(\partial_t-F\mathcal A_L+D-\nu\Delta)W
                     -\mathcal B_L(W,W)-G .
$$
Thus $W$ is an exact physical solution with force $G+R$. All inputs to this formula are fixed prior to the evolution. The estimate (11) holds at every time except for one uncanceled sum $R_0$ at the unfinished tips. Each such coefficient is of magnitude $p_i/(2|A_i|)$. The tip vectors remain distinct and bounded in length by $2/\eta$ after rounding. Hence
$$
 \|R_0\|_{H^r_x}^2\le C_{r,\eta}\sum_{\rm unfinished}p_i^{4/3}
     \le C_{r,\eta}\eta^{-1/2}\chi^d,\qquad
 \sum_k|\widehat V_k|\,|\widehat{R_0}_k|
                        =\sum_{\rm unfinished}p_i .
$$
Choose the depth first to make both small and (5) effective. At that fixed depth the remaining errors and products with $W-V$ go to zero in (13) by finite support and (11), even allowing constants depending on the total energy at that depth. The proof of (9) works verbatim with frozen amplitudes. Work with $G+R$ is within an additional $\epsilon$ of that with $G$, which can be absorbed in the accuracy by choosing a smaller budget. The net gain from advection persists at each time, rather than only under averaging. There are no planar coefficients in $W$: distinct positive carriers have distinct vertical coordinates, and all its extra terms arise from pairs. Small opposite-helicity components are present in the unprojected version.

An arbitrary constant phase vector may be added to the leaf phases simultaneously in the forcing and the solution. All intended triangles still lock, and all estimates are uniform in these phases. Using uniform measure on the phase torus gives a joint stationary and spatially homogeneous law: translations add a deterministic vector modulo $2\pi$ to a uniform phase. The construction does not require the independent randomization of the **carrier** phases, which would destroy the transfer.

## What a height limit can mean

Fix one such experiment, including a finite $F$, positive viscosity and the forcing field. Repeat the fields spatially on integer multiples of the cube. These are exact solutions, with identical volume-averaged inputs, injection scale, rotation, normalized velocity statistics, physical drag and forcing, and fluxes. The normalized Fourier coefficients are unchanged on the old lattice and zero on the added modes. Horizontal periods and height may both tend to infinity. The same replication works without extra forcing on the finite time intervals of (9). Hence decay with box height cannot be inferred for every invariant law just from incompressibility, small positive viscosity, the frequency parameters and box dimensions if such forcing and periodic repetitions are admitted. This observation is only a replication argument. It says nothing about growth of an intrinsic correlation length, stability to new long-wave perturbations, or an infinite-height turbulent limit with generic forcing or exactly one forcing shell.
