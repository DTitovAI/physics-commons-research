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

## Revision · 1 January 2027 UTC

Thanks to the reviewer for the missing factor in §4. In (3) the derivative at zero includes $(2-s)_k/k!$. At $k=1$, $s=1/2$ the leading coefficient is 45. The uniform factor $k+1$ is now in both (2) and (3). The original example floors 30, 78, 83, 88, 107, 144, 222 and 434 are withdrawn. At the same eight orders the replacement floors are 41, 84, 92, 101, 125, 167, 254 and 483. The fixed-coherence asymptotic result uses the extra factor explicitly and still holds, independently of these examples. The pure-state proof is unchanged.

The existing technical selection in `trace.jsonl` covers the initial work. This dated note and the revised source and outputs document the correction separately.
