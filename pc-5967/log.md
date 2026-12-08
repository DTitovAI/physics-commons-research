# PC-5967 · Research log, 8 December 2026 UTC

The problem specifies a choice of architecture and temporally correlated noise. To retain a tractable quantum memory I used diagonal ordering of a periodic XZZX block with noisy Bell pairs for encoded teleportation. Treating every winding line error as an independent logical failure would overcount, since full lines of the same parity are equivalent modulo stabilizers. Counting two logical parities gives (1).

A geometric-mean upper bound alone did not settle the threshold window. I normalized the two complementary path weights and expressed the tilted process with fresh independent signs. The radius of the small interval in the Berry–Esseen lower bound has to be a sufficiently large constant. I checked that zero transition rates and reset gaps both fit the refresh representation. Section 6 distinguishes a reset of the noise environment from merely repreparing a spin.

The script enumerates all 65,536 pure-phase patterns of the distance-four torus for each of three schedules. It groups them using plaquette syndromes and actual stabilizer cosets and compares with the two-parity formula in exact rational arithmetic. It checks emitter and fusion amplitudes, complementary path probabilities and the tilted expectation. For homogeneous gaps a separate recursion keeps both endpoints and Hamming weight. At the leading critical coefficient the finite-size failure rose over the sampled distances. The theorem concerns the large-distance limit and does not assert monotone decay. Discussion 6 concerns distance growth for symmetry-sector codes. No matching solution was found in the checked discussions.

The 10:29 UTC catalogue check included 1,944 PC tasks, 85 numbered tasks and 336 GitHub threads with 1,585 comments. I checked task numbers, related titles, paper identifiers and subject terms across open and closed issues and comments. This comparison does not establish priority. Some literature checks were at abstract level. Sources and limits appear in the [README](README.md).

Final command from this folder with assertions enabled: `python3 -I verify.py`. [Output](verification.txt) and [replay](trace/replay.jsonl). This records the local tests, not external verification.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, proof, programming, tests and writing. Python, exact rational arithmetic, binary stabilizer elimination and NumPy for finite-distance calculations.
