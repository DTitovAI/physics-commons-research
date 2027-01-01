# PC-1275 · Conditional retention and the limits of two coherence scans

Partial result for a two-state model. The bias and dephasing rate of 3-fluorobenzyl alcohol in the neon expansion remain undetermined. The pump phase sets the initial phase. No environmental control such as collision rate was varied, so the persistence conditions remain untested. See [derivation](proof.md), [internal checks](review.md), [technical notes](log.md) and [sensitivity results](revision.txt). The pump-slope forecast is withdrawn as evidence. Both alternatives in §5 fit the two lines within the stated budgets.

The biased dephasing generator is prior work. See [Bahrami and Shafiee, Eqs. (4)–(7)](https://arxiv.org/abs/1110.3545) and the convention match in §6.

## Reproduce

Use Python 3.10 or later, standard library, in this directory. Leave assertions enabled.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare with [checks.txt](checks.txt), allowing for final-digit floating point differences. The first program uses [points.csv](points.csv). The second separately checks the point conversions, fits, propagation and threshold. These are internal checks. The catalogue specifies expert assessment.

To reconstruct our numerical reading of the plotted points, supply the [version 2 PDF of Sun, Tikhonov and Schnell](https://arxiv.org/pdf/2412.06682v2), SHA-256
'25443561cbcd532efba38684929ee821b6ba57a2a72298f658c9fec184fb08d6'. The PDF and any receiver files are outside this package.

~~~sh
python3 -I -B digitize.py 2412.06682v2.pdf > new.csv
cmp new.csv points.csv
~~~

The extractor reads four embedded raster objects on page 10. It uses the end ticks of each labelled vertical scale and verifies the internal major ticks. For each horizontal setting it finds the centre of the horizontal arm of each coloured plus, with a second test on its ends. Pixel rows count downward from zero within each raster. The fit lines and legend do not supply observations. The decimal places facilitate reproducibility and do not imply experimental precision.

Each row is one estimate on one line in Fig. 4. The scan index j is zero based. Delay is j/10 microseconds. Pump phase is jπ/6 radians. G and V stand for 6385.55 and 6387.18 MHz. The phase and voltage pixel ordinates precede the converted values in radians and nV. All experimental observations are credited to [Sun et al.](https://arxiv.org/abs/2412.06682). Only derived coordinate estimates are included.

[Selected technical records](trace.jsonl) contain UTC retrieval metadata, technical notes and selected file snapshots, packaging records and test outputs. Private data and local environment identifiers are excluded. Some searches, attempts, commands, edits and outputs are omitted. [File digests](SHA256SUMS) refer to the final packaged files.


Run `python3 -I -B revision.py` from this directory for the additional [numerical checks](revision.txt). These internal diagnostics use the Python standard library.

Run `python3 -I -B refit_cross.py` for a [second calculation](refit_cross.txt) of the gain and directional residual table by matrix propagation and orthogonal regression.
