# PC-1275 · Preparing, losing and retaining a molecular hand

Proposed full solution for one named molecule and environment as specified in [the problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001275/). [Derivation and data test](proof.md) · [Internal review](review.md) · [Technical notes](log.md).

The claim covers a single isolated tunnelling pair with a constant bias and Markov well dephasing, including its coherent limit. The empirical check uses the pump-phase and probe-delay scans of 3-fluorobenzyl alcohol. The observations do not establish a long storage lifetime, a pressure dependence, a parity-violating shift or an absolute assignment of the hand.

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
