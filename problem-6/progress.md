# Progress on Problem 6

6 December 2026. The target is a lower input threshold on the face axis. Literature cutoff 31 October 2026. The search used no supplied solutions or third-party code tables.

- Checked the standard five-qubit protocol as a positive control. It has threshold infimum $\sqrt{3/7}$, and the exact program certifies the admissible rational input $0.6547$.
- Replaced the single-axis improvement test by closure of the convex hull of six stabilizer poles and eight sign choices of the input at the known threshold. Failure of closure would give a candidate for closer inspection, without by itself demonstrating improved distillation.
- Enumerated connected graph-state Choi representatives with output fixed, first through seven and then through eight inputs. No violation. For eight inputs the enumerator includes 2,111,013 rooted connected graph isomorphism types before local-complementation reduction.
- Switched to unrooted graphs with all output choices for nine inputs and removed two involutions on the sign assignments. The new run covers 11,716,571 connected isomorphism types at ten vertices. No violation. The connected cases with equality occur only at one, five and nine inputs.
- Recompiled both C++ programs in a clean folder and reproduced the outputs. Compared graph counts to a direct Burnside calculation. A separate integer check then accounted for all nontrivial boundary cases and split the ten-vertex graph into two six-vertex wheels.
- No exhaustive search above nine inputs was performed. Larger irreducible tensors remain the unresolved part of the search.
