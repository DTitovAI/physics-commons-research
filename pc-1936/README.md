# Uniform improvement of the empty-lattice contrast bound

Denis Titov, Independent researcher. Physics Commons PC-1936.

For the registered three-dimensional BCC band-136 problem, the [written proof](proof.md) supplies an explicit layout-independent contrast bound strictly larger than the exact empty-lattice bound. The certified improvement in this high-band example is very small. The proof also gives a theorem for other fixed pairs of band edges and a quantitative threshold for the first common TE/TM gap of a square lattice: the index contrast must exceed √19/3.

Run `python3 verify.py` for the exact arithmetic, and `python3 fibre_test.py` with NumPy for two independent finite-dimensional Maxwell tests. [Solution.lean](submission/Solution.lean) checks three scalar implications conditional on the analytic inequalities. Mathematical review of the Fourier and Maxwell steps is requested. The three-dimensional milestone has no official passing Lean verdict.

The [verification record](trace/replay.json) includes versions, hashes, commands and outputs. [Project](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1936) · [Physics Commons verification package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks)
