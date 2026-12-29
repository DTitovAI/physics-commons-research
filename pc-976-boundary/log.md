# Technical record

Dates and times in this record are UTC. This is a selection of technical work. File and calculation evidence is supplied separately. Times for groups of calculations are approximate where the original entries have no per-step timestamp.

## 2026-12-29, first pass

* Around 05:17, a comparison of the two diagonal expansion terms in the full boundary form with the one-component formula of #12352 suggested keeping both components. A test using the unlabelled kernel would not locate the two levels in an infinite signed spectrum.
* Around 05:18–05:22, used a chiral boundary graph to normalize the count, then tested the flat embedding by attaching the complementary graph in a spatial torus with one antiperiodic direction. A proof assuming the complement connected would miss cavities. Counting their parallel sections produced a bound of two per additional component. Also tested a different rule using almost-parallel boundary sections as an upper constraint. The reversed flat collar showed loss of strict rigidity in that rule.
* Around 05:23–05:24, retained the spatial and null first variations of the full boundary expression and tested the failure of pointwise spin frames on a hemisphere and a warped solid torus. Rational tests gave dimensionless energy-condition margins 23/576 and 47/576.
* Around 05:30–05:32, checked the dipole shift sign and the zero multiplicity for several components. The two shift terms average to opposite thirds in one test. A sign reversal gives a residual of magnitude 2/3.

## 2026-12-29, comparison pass

* Around 05:36–05:39, checked the problem, literature, earlier proof and the index convention. A search of the publisher record and open-access metadata located Bergqvist's abstract, without an open full text. The historical comparison is limited accordingly.
* The first submission refresh reached a pagination limit. The second follows the service's next-page links. Only titles, descriptions and linked mathematical materials enter the comparison.
* A weighted two-component equation interpolates between the full operator and the eliminated equation where the inward expansion is strict. Shrinking the expansion with a spatially varying profile then gave a separate test of continuity. Two disjoint caps make both limiting one-component levels small. Constant shrinkage leaves both levels away from zero.
* Around 05:40–05:42, wrote the Schur complement count with a strict cut and min–max error estimate. A bound for the derivative terms on the two caps gave the coefficient $595/16$. Independently of the graph deformation, the Green pairing with the chirality operator gives zero reference index for both kernel and adjoint counts.
* Around 05:45, made the common-gap transport argument explicit for varying metrics. Tested inertia and nullity by rational elimination, including singular matrices. Checked the change of measurement for a constant boost and the size of the two-cap bound. The change of determinant prevents interpreting the boost as an external basis change alone.
* Around 05:46–05:48, checked Reall's propagation equations, Bär and Ballmann's cut convention, and the use of a spectral boundary projection in Mondal and Yau, §3.2. Recorded adverse examples and the limits of the literature comparison.
## 2026-12-29, normal observers and comparison

* Approximately 06:06–06:17 UTC. Minimized a norm of changes of the normal field. Tested two shear weights giving different answers on a torus. On radiative cuts a constant nonzero shear weight can change the limiting mass. Kept the trial-pair Gram matrix under a bounded boost and checked the sharp quadratic coefficient $2/3$ by a second calculation.
* Around 09:06–09:17 UTC. Located the formula discussed in Szabados §8.2.3, checked its bibliography against the 1992 volume and compared with Reall. Tested strict convexity with both shears zero. Access to the complete Bergqvist paper remains unresolved.
* Around 09:19–09:26 UTC. Compared all pairs with one component equation and constant nonzero reconstructed determinant. Introduced a variable multiplier, estimated the entire real complement and normalized a tangent trial exactly. A separate polynomial computation gave the coefficients $1/48$ and $1/65$.
* Around 09:26–09:33 UTC. Compared densities on cylindrical vacuum solutions, checked zero flux, matched the earlier torus and found the obstruction to a local scalar repair. Combined the period and asymptotic tests. Checked the reduced trace data at one-sided degeneracies. A singular-value bound can spoil strict rigidity.
* 09:43:02–09:44:06 UTC. Refreshed the catalog, submission search and versions of the two relevant proofs. Searches for PC-976 and related spinor and Bartnik terms used open and closed submission texts. Direct PC-976 titles were #1809 and #12352. Both fixed versions and corresponding branch versions matched the previously consulted papers. The PC-976 number within #12719 is incidental to a different problem.
* From 09:44 UTC. Compared the two notions of flat normalization, checked the external references and assembled the signed and reduced results into one partial submission. Replayed the calculations. The code in this folder covers only the material of this submission.

## Commands and records

Run the four commands in the [reproduction guide](README.md). [check.py](check.py) tests signs, crossings and the singular limit. [observer_check.py](observer_check.py) tests the observer estimates. [pencil.py](pencil.py) evaluates a separate finite pencil. [verify.py](verify.py) checks the perturbation coefficients, rational mass bounds and cylinder identities. The associated outputs are in the same directory.

[Selected technical evidence](trace.jsonl) includes mathematical excerpts, provenance, tool inputs for the checks and their outputs. File modification times timestamp the snapshots and need not equal discovery times. This selection omits other commands, outputs and draft material. It is a partial technical record.

## Scope revision · 2026-12-29 UTC

Reorganized the existing results around (5) evaluated in the supplied normal frame. Rechecked the reference normalization, flat kernel, reversed collar, two strong-field examples and both asymptotic expansions. Added scope.md and cap_check.py. The latter checks signs and finite identities, with negative controls. Replayed the four original programs and matched their archived outputs. The original trace records the earlier selection of observable.

This entry covers the revision. The linked technical trace covers selected work on the previous version.
