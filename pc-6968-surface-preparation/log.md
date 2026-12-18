# Technical development log for PC-6968

1. Separate the global preparation error from the bulk normalization. The simplest example uses a four-dimensional code on a single face of a five-dimensional slab. Check the pole at zero inverse temperature separately.
2. Strengthen the geometry by imposing identical spins and one fixed translation-invariant bulk interaction. Pair every interior check with a switch in the next layer. The unpaired checks survive on the free surface. Include a coupling between adjacent check signs.
3. Eliminate switches only. To prove analyticity use connected subsets of overlapping supports in the normalized trace. Derive the deletion bound with explicit constants. Removing the surface is justified for the real pressure limit only.
4. Condition on the other layers and establish uniform positive surface fields. Count components by Euler tours. A single winding loop need not be a boundary. Remove the union of all winding components by one injection. Construct a local filling rule even when some other component is bad.
5. Use thickened copies of anticommuting logical membranes. A mixture can hide perfect classical correlations. Factor only on a fixed product input. Add an interacting periodic direction and select many separated tests there. Amplify the bound without assuming independence under the target law.
6. Check the switch identities, expansion constants, binary complexes and a classical saturation example. Check the scalar inequalities separately in Lean. Compare to the earlier toric-code and Gibbs-state results and distinguish the literal zero-temperature-parameter convention from the pressure formulation.

[The selected UTC record](trace.jsonl) contains the public question, search terms and matching identifiers, source metadata, technical checkpoints, file versions and test results. The [proof](proof.md) and [tests](check.py) here supersede earlier versions in that record. See [source comparison](review.md) for the scope of the checks.
