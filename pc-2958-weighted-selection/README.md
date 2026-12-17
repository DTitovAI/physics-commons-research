# PC-2958 · Selecting phases in weighted layered systems

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2958) · [Proof](proof.md) · [Earlier unweighted work](https://github.com/OpenRSI-Foundation/physics-commons/issues/1643)

**Proposed partial solution.** The earlier PC-2959 submission covered the loopless uniform height model. The new assertion concerns positive nonconstant activities and variable interaction strengths. Section 7 gives a sufficient test on the original spin data and an example with three tied centres and only one selected centre. This is a high-dimensional result for each fixed finite model. The lattice limit is taken at fixed dimension.

The change in the proof matters. An unweighted counting inequality need not survive conditioning on two walls or reweighting. Section 3 pre-reflects a whole excursion, applies the specific expansion in Peled's Theorem 4.2 and transfers it by integrating over superlevel sets of mass. Sections 5 and 6 use pressure and weighted resampling. In particular orientations of a finite flippable component need not be equiprobable. Please review these steps, the joint defect estimate, and the interface count.

## Verification

In this directory run

```sh
python3 -B check.py
python3 -B weights.py
python3 -B stress.py
lean Height.lean
```

The scripts use the Python standard library. [Main test output](checks.txt) and [Lean report](lean-report.txt) are included. The small torus checks examine the reflection and shift, including intermediates leaving the strip, and the maximal eligible negative flip. The weights test compares integer exponents of a weight with a four-site plateau, deliberately removes the plateau in a control, and tests the nine-layer example exactly. The stress test checks local geodesic repairs and path marginals. The Lean 4.35 file proves arithmetic implications only. These checks do not certify the infinite-volume argument. The official package was inaccessible (HTTP 401), so the work is based on the public question and has no official checker result.

[Technical record](trace.jsonl) is a selected UTC record of source retrieval, searches, intermediate versions, tests and technical findings. Earlier uniform drafts are superseded by the weighted proof. Personal paths are redacted as marked. [Hashes](SHA256SUMS) identify the files. Independent review of correctness and novelty is requested.
