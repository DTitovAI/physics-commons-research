# PC-141 · YM-D11 · Four-dimensional SU(2) Wilson flow

A partial result by Denis Titov, Independent researcher, with OpenAI Codex. For expert review. [Problem](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D11/) · [Results and proof index](proof.md) · [Prior work and limitations](audit.md).

The estimate for the Wilson initial law is in Parts I–III. For the conditional equivalence and the exact budget for local observations read I and IV–VII. The fixed physical circle on the selected Wilson family remains open.

## Reproduce the diagnostics

From this directory run each command with Python 3.9 or later. Only the standard library is used. The checks are deterministic and do not require a network connection.

~~~text
python3 -I -B flow.py
python3 -I -B heat.py
python3 -I -B words.py
python3 -I -B obstruction.py
~~~

* [flow.py](flow.py) compares the ordered square and cube formulas, force, commutator and divergence on 48 signed planes of a fixed random field.
* [heat.py](heat.py) tests a truncated Poisson mixture at seven times and checks exponent arithmetic with exact fractions. These kernel checks are numerical.
* [words.py](words.py) tests the powers of commutator words through order three on a noncommuting constant connection, including negative parameters and orientation.
* [obstruction.py](obstruction.py) verifies the exact moment matches and first mismatches through parameter 24, plus the finite one-plane evolution identity on three mesh sizes.

[Recorded output](check_output.txt) · [Reruns](trace.jsonl) · [File snapshots](history.jsonl) · [Selected original technical events](development.jsonl) · [Development notes](log.md) · [Checksums](SHA256SUMS).

On systems with shasum the manifest can be checked with the following command.

~~~text
shasum -a 256 -c SHA256SUMS
~~~

The tests do not verify the general theorems or select a continuum measure. No official checking program is available for this problem. The posted text and data are under CC BY 4.0 and the code is under Apache-2.0.
