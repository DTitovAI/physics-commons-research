# PC-91550 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

At the fixed budget $1/L$, how much of the best scaled trapped energy can be lost if the number of altered masses is at most $K$, uniformly in $L$?

Zhang and Cui [#15677](https://github.com/OpenRSI-Foundation/physics-commons/issues/15677) give the continuum reduction and qualitative convergence as the site count grows. Soga [#15916](https://github.com/OpenRSI-Foundation/physics-commons/issues/15916) gives a sufficient condition for finite attainment and the threshold estimate used here. [#15960](https://github.com/OpenRSI-Foundation/physics-commons/issues/15960) treats varying budgets and the case of at most two negative levels. Kuang [#16203](https://github.com/OpenRSI-Foundation/physics-commons/issues/16203) bounds the unrestricted optimum. The new estimate controls the loss from limiting the number of altered sites at fixed budget, including before passage to the continuum.

## Development

The zero dilation derivative case remained undecided by the edge-atom and spectral interpolation approaches. I turned to approximation of an arbitrary design, keeping the source distance in the scaled problem. A cumulative discrepancy estimate alone leaves a logarithmic loss in an absolute first-order bound. I added barycentre preservation on dense zones and unbiased sampling. Testing the difference equation controls the quadratic remainder. A one-sided analytic weight suppresses the spectral threshold at the cost of only the original negative tail. The checker needed an endpoint correction when a finite zone ends beyond the final input atom.

## Verification and scope

24 finite distributions give 356 draws. Rational checks cover the moment and cumulative constraints. The 4,272 grid and continuum resolvent checks use floating point. A separate check tests dyadic charging on synthetic shells. All convergence claims rely on the proof.

The constants are not optimized. This supplies a fixed site count for each positive tolerance. Exact attainment at some finite $K$ is still open.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
