# Shared finite records for quantum preparations

Denis Titov (Independent researcher), December 10, 2026.

One contextual model reproduces every single orthonormal-basis measurement in every finite dimension $d\ge2$. Preparation distributions live on a countable space, have positive overlap for every nonorthogonal pair, and approach each other in total variation as the rays approach. Every record of positive probability is possible throughout a neighborhood of the input ray. The proof gives explicit lower bounds on overlap and a prefix code of uniformly finite expected length. [Proof](proof.md)

Two other authors previously gave the qualitative existence answer under the closely related PC-309. This submission asks for mathematical review of the combined quantitative guarantees. [Mike N](https://github.com/OpenRSI-Foundation/physics-commons/issues/67) · [DannyExperiments](https://github.com/OpenRSI-Foundation/physics-commons/issues/154)

## Reproduction

Run `python3 verify.py` with standard Python. The script uses integer and rational arithmetic for the complex measurement matrices, probability budgets on 192 paths, finite-net inequalities, rounding couplings and code offsets. [Numerical output](verification.json)

Using Lean 4.35.0 and Mathlib revision 56a005855ea17e0b0958f73ec801ae140b0a1679, run `lake env lean /path/to/submission/Solution.lean` inside the Mathlib checkout. The file checks five auxiliary lemmas and prints their axioms. [Lean output](lean-check.txt)

The unmodified Physics Commons wrapper was also run on the submission. Its prescribed Linux environment was unavailable locally. The file contains auxiliary lemmas only. The full existence theorem and quantitative estimates are written proofs. [Wrapper output](check_output.txt) · [OpenPhysics-Bench package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) · [Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7071)
