# PC-91658 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The finite even-size comparison for c=1 and for an explicit mixed-state range, including all sufficiently large sizes for each fixed 0<c<1.

None located. [#16485](https://github.com/OpenRSI-Foundation/physics-commons/issues/16485) is the problem proposal. Bugu proves equality of the limiting exponents and reports finite even-size numerical agreement.

## Development

I first considered a Gaussian comparison in the squared radius. Binomial interpolation controls the atom at zero, but matching values alone does not fix the slopes at positive knots. Three uniforms give a kernel with a positive five-dimensional lift. Correcting a convolution only on the central odd cell gave an exact comparison in the length. A separate Hermite lower bound covers powers above one. For positive floors I used a truncated inverse convolution and bounded the fourth derivative of its remainder.

## Verification and scope

The script checks selected knot identities, the rational enclosures in the Hermite inequality, and eight finite instances of (2). The all-size argument is analytic.

Mixed finite cases outside the sufficient test for N>2 remain unresolved here. The pure-state argument compares Laplace transforms in the length, then controls the upper half of the Chernoff parameter range by a fourth-moment inequality.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, standard-library fractions and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Exploratory estimates and failed checks are superseded by the proof and final successful run. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
