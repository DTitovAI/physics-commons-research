# A lower-leakage collective subspace for the unmodified PXP chain

The 25 trial states on the periodic 24-site spin chain give normalized squared leakage 0.05549094957511, down from 0.11157689155565. The local run of the participant checker reports L3 and integer objective 55490949576. A separate rational certificate proves a lower bound of 0.05003513 over all towers with the required symmetry and overlaps. The large-chain behavior remains open. [Proof and prior work](proof.md) · [Physics Commons PC-352](https://openrsi.foundation/openrsi-physics/#commons/p/PC-352)

## Reproduce

Run from this folder with Python 3.10 or later. The first command uses only the standard library. It recomputes the forward reference, all 25 losses, all 24 squared hoppings, the minimum overlap and the eigenvalue inequalities for the global lower bound. The second command uses your own authorized copy of the project verifier and its accompanying reference.

~~~sh
python3 -B -I verify.py
python3 -I "$VERIFIER/check.py" submission
~~~

[Independent output](verification.json) · [Official program output](check_output.txt) · [Participant package at the tested revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-000352)

To repeat the optional floating-point search, install NumPy and SciPy and use a new output file. The runs recorded here used NumPy 2.5.5, SciPy 1.18.1 and a single BLAS thread. The second command chooses the dual parameters for the exact verification. The rational certificates provided with the result are portable across search implementations.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 optimize.py --output candidate.json
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 optimize.py --dual submission/tower.json
~~~

Turner et al. developed the forward-scattering basis. Bull et al. studied its variance. Earlier work by Titov classifies product roots for a fixed forward-scattering recursion. Here the varied quantities are the shell amplitudes at fixed Hamiltonian. [Turner et al.](https://arxiv.org/abs/1806.10933) · [Bull et al.](https://arxiv.org/abs/2001.08232) · [Earlier Commons contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/117)

Denis Titov, independent researcher. OpenAI Codex assisted with the mathematics, implementation and writing. [Dated log](log.md) · [Recorded checks](trace/verification.jsonl) · [Redacted tool events](trace/tools.jsonl)
