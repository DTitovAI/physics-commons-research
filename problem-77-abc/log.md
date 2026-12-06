# Research log · 6 December 2026 UTC

Denis Titov with autonomous OpenAI Codex (GPT-6). The [sources](README.md#sources-and-scope) and [redacted activity record](trajectory.jsonl) describe the inputs. This log reconstructs the main attempts from local commands and saved outputs. It omits account details and private paths.

## Discovery

1. Checked the public catalog, existing issue titles, task rules and D19 comparison. Distinguished Frontier Problem 77 from the separately numbered PC-77. The already public D19 description included its score, winding data, link count, entropy estimate and verification summary. No corresponding solution files were obtained. Only the statement and checker were taken from the gated task.
2. Integrated the ODE in double precision using a Taylor series and scanned $x+y=\pi/2$, $z=\pi/4$. The involutive reverser $(x,y,z)\mapsto(\pi/2-y,\pi/2-x,\pi/2-z)$ makes returns to its fixed locus useful numerical seeds. The scan found a point near $x=1.73796256676042$ of approximate period 15.82797345 and winding $(1,1,1)$. A refined scan near it exposed related longer cycles. These floating-point seeds have no status in the proof.
3. A first covering attempt failed to bracket several events. Another passed 73 of 79 links in exploratory testing. Changing the taper of the two rectangle widths and shortening individual flights gave an 89-link first-return construction with windings $(2,2,0)$ and $(3,3,-1)$. The local checker reported L4 with 35,008 work units. The upper times were approximately 32.44204 and 48.38719. This intermediate version was not separately submitted.
4. The long cycles suggested transitions between two nearby sections related by swapping the horizontal coordinates, translating them and reversing the vertical coordinate. Short periodic sign words were refined by multiple shooting. Five-letter contexts separated the target offsets better than three-letter contexts. The final centers and candidate eigendirections use averages over the four seven-letter extensions at each node. Section planes and lifted crossings were then reimposed. The generator uses a deterministic Euler circuit to place all 64 individual return paths in the four official chains.
5. Parallel diagnostic tests passed on 96 initial links and then all 612. The unchanged official checker run on the final file gave 57,486 Taylor steps and 229,944 work units, L4 and score 100. The separate graph audit bounds mean return time under the fair code by 16.068771426 and gives the entropy estimate in the proof.
6. An independent integer integration initially left the exit at link 2 undecided. Recentring the time of the intersection resolved it. The cover-only replay then passed on 7,758 final boxes. Point diagnostics showed that requiring unit expansion on every small step was too restrictive. In the derivative replay, an unweighted cone and a coarse event enclosure left link 10 unresolved. Using a weighted cone, allowing short local contractions and proving expansion across one entire return gave strict bounds on all 22,994 final boxes. The certificate remained unchanged throughout these tests.
7. A second compilation with undefined-behavior checks reproduced the interval output. Four deliberately corrupted copies were rejected by both verification routes. A clean rebuild of the floating-point generator on the same machine reproduced the input byte for byte. Only one submission is proposed.

## Rebuild the search

Use Python 3.12 with NumPy and SciPy in the `search` directory. The search machine had NumPy 2.3.5 and SciPy 1.18.1. On macOS the commands are

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
c++ -std=c++17 -O3 -ffp-contract=off -dynamiclib field.cpp -o field.dylib
python3 -B build.py fresh
cmp fresh/transport.json ../submission/transport.json
python3 -I /path/to/check.py fresh
```

On Linux replace `-dynamiclib` with `-shared -fPIC` and keep the output filename. The discovery code uses floating point and the last digits of rebuilt frames may depend on the compiler and linear algebra library. Always check a changed file anew. The published certificate can be checked without rebuilding it.

To inspect the original numerical scan and the intermediate two-cycle example, use

```sh
python3 -B field.py
python3 -B words.py
python3 -B make.py small '{"small":0.32,"big":1.41,"maxlen":0.94}'
python3 -I /path/to/check.py small
```

The optional `crossing.py` probe takes a side sign, seed index, lower and upper offsets, number of grid samples and time cap. The final graph generator has its own seed list. To reproduce the rigorous checks and negative controls on the archived input, use the [verification commands](README.md#reproduce).
