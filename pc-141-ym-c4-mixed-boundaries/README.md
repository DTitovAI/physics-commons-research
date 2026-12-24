# YM-C4 · Mixed boundaries and the winding sector

Denis Titov · Independent researcher

Read [the statement and scope](proof.md), then [the ratio iteration](1-test.md), [removal of free faces](2-limits.md), [finite cylinder estimates](3-paths.md), and [the winding bound](4-winding.md).

The plaquette estimate requires the three-ratio hypothesis. The winding result does not. The open question is whether the required decay holds at every sufficiently large inverse coupling in all free-box limits.

## Reproduce the controls

From this directory use Python 3.9 or newer with the standard library, assertions enabled. No network or downloaded data are needed.

~~~sh
python3 -I -B geometry.py
python3 -I -B certificate.py
python3 -I -B walk.py
~~~

Compare with [recorded output](check_output.txt). The last script checks floating-point tolerances. The rational certificate uses exact comparisons with a few decimal values printed for convenience. The [internal audit](audit.md) explains their coverage. The [technical summary](log.md) and [recorded replays](trace.jsonl) are a partial record. The [manifest](SHA256SUMS) covers all other files in this directory.

Text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
