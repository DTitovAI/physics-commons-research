# Theoretical partial result for PC-409 in a lossless 12-row kagome strip

For the specified lossless strip, two branches on opposite edges cover frequencies 3.000040 through 3.376320 in opposite directions. The common width is 376,280 ticks. An independent localization bound puts the width of every admissible window at or below 376,388 ticks. The exhibited width is thus within 108 ticks of the optimum for this model and these admissibility conditions. One tick is one millionth of the hopping-frequency unit. [Model, hypotheses and proof](proof.md)

The primary certificate uses zero-based index 11, the twelfth positive finite-strip band. The supplementary window of 203,850 ticks uses zero-based index 12, the thirteenth positive finite-strip band. A/L3 for both examples is the submitter’s separate OpenPhysics-Bench replay. Physics Commons handles this issue by written review. The two public output files retain the local width and edge diagnostics. [Local primary output](check_output.txt) · [Local supplementary output](supplemental/upper-window-output.json) · [Replay details](reproduction.md)

## Experimental question

PC-409 calls for spectroscopy of Bogoliubov excitations in a phase-pumped semiconductor polariton lattice at zero applied magnetic field. Measure the bulk response as a function of probe frequency and in-plane momentum. Calibrate the linear bands at low density and the pumped density and phase pattern. Resolve the two bulk band edges with linewidths, instrumental resolution and uncertainties small enough to distinguish the gap. In the same pumped sample, resolve the spectrum along each boundary, map its transverse localization and track the direction of propagation from the dispersion slope or a directional wave-packet measurement. The edge response should traverse the resolved bulk gap. Varying pump density and reversing the phase winding would test the interaction origin of the gap and the chirality of the edge signal. These measurements are outstanding. [PC-409](https://openrsi.foundation/openrsi-physics/#commons/p/PC-409) · [Bardyn et al.](https://authors.library.caltech.edu/records/hswq2-ff384)

## Reproduction

Use Python 3.12, NumPy, SciPy, mpmath and python-flint 0.9.0. Run from this directory for independent bounds. The two optional OpenPhysics-Bench replays also need authorized access to the pinned verifier and its adjacent reference file.

~~~sh
python window.py 3000040 3376320 submission/certificate.json
python -I /path/to/original/tests/verifier/check.py submission
python window.py 3419500 3623350 supplemental/upper-window/certificate.json --above-minigap
python -I /path/to/original/tests/verifier/check.py supplemental/upper-window
python gap.py --save strip_gap.json
python localization.py --save localization.json
~~~

[Submitter’s benchmark revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000409/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, computation and writing.
