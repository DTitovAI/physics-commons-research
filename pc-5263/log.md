# PC-5263 · Research log, 8 December 2026 UTC

PC-5263 asks how optical symmetries constrain field observables. I considered a cyclic symmetry first, and retained the input-state dependence as a character projection. A check of the pair rule alone was insufficient because a thermal product also permits the same pattern of zero moments. The next step was to keep only alternating cross-pair edges. A search for complex Gram polygons led to earlier work on Bargmann invariants. The polygon is attributed in the text.

To check physical reachability, I tested the two operator orders separately. Averaging over one-step shifts swaps those inequalities, which is why the shifted matrix was used only for a lower bound. Independent squeezed pairs reconstruct the optimizer. The four-mode test uses phase conventions that alternate creation and annihilation. Dropping any one measured edge admits a coherent-mixture completion. The finite pump proof adds number-moment control because norm convergence on its own does not control the observed correlations.

The checks include 2,401 charge projectors, 297 polygon boundary cases, Fourier reconstruction on six cycle lengths and 140 examples of unequal edges with numerical primal/dual agreement. Independent changes to the phase and to the loss of each mode preserve the normalized loop. The Fock sum is truncated for a check only. The exact formula in the proof uses geometric sums. Discussion 333 uses a related optics review for a different problem about the Chern number. Discussion 140 concerns thermalization. Neither supplies the result proposed here.

The 10:29 UTC catalogue check included 1,944 PC tasks, 85 numbered tasks and 336 GitHub threads with 1,585 comments. I checked task numbers, related titles, paper identifiers and subject terms across open and closed issues and comments. This comparison does not establish priority. Some literature checks were at abstract level. Sources and limits appear in the [README](README.md).

Final command from this folder with assertions enabled: `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl). This records the local tests, not external verification.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, writing and checks. Python, rational arithmetic and NumPy for Fourier, covariance, duality and loss tests.
