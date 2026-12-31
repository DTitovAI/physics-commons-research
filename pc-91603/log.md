# PC-91603 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

All $\lambda>0$, with the boundary field in the question, the ground-state limit first and then the spatial limit along even $L$.

[#15757](https://github.com/OpenRSI-Foundation/physics-commons/issues/15757) is the proposal by Xiaotian Li. No earlier solution to this identification was found in the checked submissions. The product is known for the periodic Bethe matrix element and for the discrete six-vertex polarization. The missing point described in §1.6.3 of D’Alimonte is the magnetization in the symmetry-broken quantum state.

## Development

The discrete reversal computation suggested looking for height reflection in continuous time. The spin state gives a transformation on gradients. The commutator estimate and the semigroup bound allow coupling whole histories. An unbounded path in the translated sample must meet a circuit in the first sample. This fixes the magnitude of the offset, and the biased sign law fixes its sign. A test of the boundary coefficient initially used twice the required value in its comparison expression and was corrected. The proof and the rung weights use the coefficient in the question.

## Verification and scope

The checks compare 3,282 exact height histograms from two finite constructions and test the scalar formulas at six couplings with decimal arithmetic. They do not verify the infinite-volume argument.

The proof uses the full one-site shift assertion of Aizenman, Duminil-Copin and Warzel, Proposition 1.3, and their infinite-volume loop results. Section 2 extends the symmetry to imaginary-time histories. Section 4 determines the additive height constant by a planar crossing in a coupling of the opposite wired phases. The final scalar evaluation uses D’Alimonte. We make no claim about identifying the subleading Bethe eigenvector.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
