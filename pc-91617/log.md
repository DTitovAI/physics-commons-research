# PC-91617 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The entire five-phase bound with a quantitative correction for mixed states. The proof also allows a sixth independent phase in the first two columns of F.

[#15871](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871) poses the question. Seven Bits, Appendix C already proves the four-bit inequality. [#16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) also proves it and gives an equality test. [#16068](https://github.com/OpenRSI-Foundation/physics-commons/issues/16068) estimates the gap depending on the phases. The additional result here is a gap depending on the input purity even at phase choices admitting equality for pure states. It follows from coupling complementary principal minors. The classical certificate uses one cube.

## Development

Vertex coordinates made it possible to estimate conditional entropy in the three different pairings. A plain sum-of-squares entropy bound fails for the uniform distribution on three outcomes. Conditioning on the product of the two classical signs instead gives a polynomial test on a cube. Low-order tail truncations failed. Six tail terms gave a certificate with no subdivision. The comparison with submission 16058 then motivated retaining the discarded determinants in all three conditional measurements. Opposite edges and the third split together improve the first purity coefficient from 1/ln(2) to 1+1/ln(2). A subsequent comparison with 16068 and the Seven Bits appendices established that the original lower bound was already proved there. The submission concerns the added purity term and sixth phase.

## Verification and scope

The standard-library script checks all 960 coefficients of the scalar certificate in rational arithmetic. There are 948 positive values and 12 zeros. A separate exact interpolation gave the same array. Numerical cross-checks covered 1,208,704 five-phase cases, 2,845,568 six-phase cases and 48,001 Gram inputs. The measurement and exterior-product identities are proved analytically.

Section 5 proves the purity correction without requiring all four bases to be mutually unbiased. No optimality of the purity coefficient is claimed. The finite Bernstein certificate covers the closed cube, including zero-probability branches.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. Exploratory tests also used NumPy. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, exploratory calculations, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
