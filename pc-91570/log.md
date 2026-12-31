# PC-91570 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

How small can false acceptance be for general private mixtures, without a matching hypothesis, and how does it depend on phase overlaps of products of rows?

Zhang and Cui [#15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) prove $\liminf N^2\beta_N\ge1/2$ and the flat support identity. Soga [#15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831) gives the prime upper bound $1/N$, an abelian optimum and a conditional converse using matchings. I retain the two tag traces and derive a different obstruction from an input marginal and cancellation on the forbidden input diagonal.

## Development

Counting a matching requires control of its size. Instead I averaged the one-tag projection over the amplitude of the remaining photon. This gives mean-square control of the marginal of the two omitted inputs, independent of the rank. Fractional trimming of both coordinates controls the cost of nonuniform rows. Cancellation of a pair and its reverse on the input diagonal forces additional ordered completions. Testing the argument on equal Fourier pair sums shows the limit of using only this diagonal constraint.

## Verification and scope

21 rational networks give 713 nonzero blocks and 18,752 supported ordered completions. Fock coefficients and phase cancellation are checked with exact fractions, the price inequality with floating square roots. Additional checks cover the Fourier obstruction and fractional trimming. The asymptotic estimates are analytic.

The universal inverse-$N$ lower bound for primes is open. The four-entry obstruction in the last section tests a step of the argument. It does not construct a physical protocol.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
