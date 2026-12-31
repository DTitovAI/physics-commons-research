# PC-91631 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem. The isotropic Rokhsar–Kivelson Hamiltonian with only four-edge moves, excluding its entire kernel, for every sufficiently large short side and even area.

[#15881](https://github.com/OpenRSI-Foundation/physics-commons/issues/15881) is the proposal by Xiaotian Li. No earlier submission settling this question was found. Xu proves the lozenge estimate at bounded aspect ratio. Here a local comparison of active averages replaces the terminal volume estimate in that proof.

## Development

The global remainder after (32) of Xu depends on the volume. I first considered resampling large bands with a guard against a wholly inactive region. The useful projection averages only the active fillings in each exterior fiber and fixes every inactive one separately. The two exceptional pieces are orthogonal on the active union, and conditional planting controls each mixed term. A second split makes it possible to stay in planar squares and close the terminal estimate within a fixed scale ratio. I isolated the arbitrary-function bounds in Appendix E before substituting the new projection. The last test returns to the original orbit projection.

## Verification and scope

Python standard library. An open patch test covers 1,550 fillable boundary deletions, 8,050 fillings (436 inactive), 7,791 undirected moves and 3,100 exact projection comparisons. In 116 mixed fibers, centering alone leaves a nonzero common vector, explaining the need for active support. The program also checks constants in the angle argument and 144,171 side pairs. The uniform bound follows analytically.

The new two-block argument compares all active fillings even when local flip orbits differ. It uses Xu’s planar ratio mixing, planting, local repair and defect-writing estimates, and the sine-bell lemma. The local move certificates in that preprint are cited inputs. The proof covers the specified RK point only.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.
