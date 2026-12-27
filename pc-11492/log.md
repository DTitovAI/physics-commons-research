# PC-11492 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The growing finite-top alternative in PC-11492. Take m₀ = N, or any finite m₀(N) tending to infinity, in the whole-space toy hierarchy with (H1)–(H4) and fixed κ > 0. The physical microscopic model is outside the claim.

No earlier submission for PC-11492 was located in the catalogue, contributions or checked issue texts. [#7814](https://github.com/OpenRSI-Foundation/physics-commons/issues/7814) concerns PC-11491 with κ = 0 at low fixed orders. [#5015](https://github.com/OpenRSI-Foundation/physics-commons/issues/5015) proposes a different nonlinear many-particle question.

## Derivation and tests

Starting from the macroscopic Fourier equations, the missing factor at the last creation led to a velocity trace estimate with a bounded arctangent multiplier. Counting whole ancestry paths in the switched-parent term revealed a possible cancellation missed by checking only endpoint velocities. The resonant-plane norm shows that the excluded sets have negligible weight. Direct flux returns then determine a geometric energy recursion. Testing the terminal residual against the exact hierarchy avoids uniform bounds on the number of branches.

The first program uses exact label identities and checks the phase derivative on all 873 ordered-parent trees through six old births. The second checks weights, Gaussian returns and the norm of an age integral. The unit bound attempted for one squared weight factor failed. Its correct maximum is 81/64 and boundedness suffices. The numerical diagnostics do not establish convergence.

## Scope check

For radial potentials the tensor is exactly (1.19). In general the unscreened Fourier tensor is used, with an explicit example showing why its isotropic simplification can fail. No convergence rate, fixed-N infinite hierarchy construction or zero-diffusion claim is made.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.
