# Problem 44 · Area lower bounds for global Rydberg CZ gates

Denis Titov · Independent researcher · DTitovAI

**[Proof](proof.md)**. Any first-order amplitude-robust pulse in the benchmark model has area greater than 14.3187 with the stated tolerances, and greater than 14.3187372 in the zero-error case. These apply to duration under the unit amplitude cap. Exact optimal times remain open here.

## Reproduce the two exclusions

With Python 3.12 and python-flint 0.8.0, from this directory run

~~~sh
python bounds.py
python crosscheck.py
~~~

Only [finite.json](finite.json) and [exact.json](exact.json) supply data. No optimized pulse, external material, search code, solver, network, or benchmark checker is required for the exclusions. The main output is in [verified.txt](verified.txt). The [second evaluation](crosscheck.txt) uses formal series, a different circle and elementary bounds for the infinite sums. Both replays use the same proof and phase accounting. See [review.md](review.md) for scope and refutation attempts.

## Separate finite witness

Pass the **submission** directory, containing just [pulse.json](submission/pulse.json), to the official Problem 44 checker in its original environment. For example, from the directory containing the benchmark checker run

~~~sh
python check.py /path/to/submission
~~~

[Recorded verdict](check_output.txt). This independently designed 2,048-segment example is a calibration. The program tests the pulse. Both lower bounds require mathematical review and separate computation. For optional floating-point diagnostics run **python stress.py** with NumPy. See [stress.txt](stress.txt).

[Development notes](log.md) · [Selected technical snapshots](trace.jsonl) · [File integrity](SHA256SUMS)

The snapshots include preliminary and superseded calculations. Personal data have been excluded. Their record covers part of the work. Verification uses the final top-level files. Text and data are under CC BY 4.0 and code under Apache-2.0.

