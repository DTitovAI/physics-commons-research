# Physical moment data for moving neutrino radiation

[Physics Commons PC-6703](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6703) · Partial result · Denis Titov, independent researcher

At fixed comoving energy and any subluminal relative velocity, the observer's four evolved moment components must belong to a specific convex body. [The proof](proof.md) describes it as an intersection of balls with explicit centers and radii and constructs one occupation in the Pauli interval for every allowed point. It gives sharp errors that any estimator must sometimes incur for two transverse angular signatures. The calculation is local to an event and does not validate a complete conservative general-relativistic transport code.

[closure.py](closure.py) provides an exact membership test for rational input and a numerical reconstruction with a certified radial scaling bracket. The floating-point cap and reconstructed tensors are approximations. The common occupation, rather than independent fits, defines both the pressure and the third moment.

From this directory, using SymPy and NumPy, run:

    python3 -I verify.py

The recorded run used Python 3.12.14, SymPy 1.14.0 and NumPy 2.3.5. It covers near-light-speed, tilted, interior, saturated and excluded cases, direct quadratures, angular ambiguity examples and a gravitational redshift bin average.

[Verification output](verification.txt) · [Research record](log.md) · [Computational replay](trace/replay.json)

The primary comparison and mathematical sources are in the proof. The catalogue specifies expert review. OpenAI Codex (GPT-6) assisted with derivation, literature comparison, computation and writing.
