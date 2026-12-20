# Work log, 20 December 2026 UTC

- Read the proposal and retrieved the original angular moment and signed density arguments. The initial strategy was to improve the control of B by the axial mass. Shapes with a thin outer ring require attention since B vanishes at height zero.
- Explored heights on uniform numerical meshes with NumPy and the SciPy cumulative trapezoid rule. At index 3.1 the negative magnitude was about 0.01824 and the endpoint B about 0.02695. These numbers were used only to select rational thresholds. Estimates near 3.13 lost the required margin in one exploratory version.
- Inverted the profile and compared its density with a line vanishing at height 1.2. Replaced numerical integrals by polynomial bounds and 70 rational subintervals. The signed comparison uses the same angular-moment structure as the proposers.
- Ran **python3 -B check.py**. Exact rational checks in [checks.txt](checks.txt) leave a margin greater than 0.0009. No claim on the minimizing shape.

[Selected technical record](trace.jsonl) includes retrieval metadata, development notes, files and check results. It omits some searches, exploratory arrays, commands, edits and output. Times are recording times.
