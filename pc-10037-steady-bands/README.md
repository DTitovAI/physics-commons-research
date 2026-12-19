# PC-10037 | Accumulating steady vorticities

Denis Titov (DTitovAI), Independent researcher

Partial answer to the [non-isolation question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10037). For Morse stream functions with regular walls, the criterion tests the Dirichlet kernel by integrals on individual level circles. If it detects every mode except rotation, smooth inequivalent equilibria accumulate in the vorticity $C^1$ norm. Unbounded slopes at centers and distinct laws on different components are allowed.

The affine law case holds without the Morse or kernel restrictions. A family on noncircular ellipses illustrates the mechanism with a positive kernel vector and an unbounded slope. Arbitrary degenerate flows are outside the general criterion.

* [Main theorem](proof.md) and [affine case and singular example](example.md)
* [Prior work and internal checks](review.md)
* [Development log](log.md) and [selected technical record](trace.jsonl)
* [Local algebra](check.py), [recorded output](checks.txt) and [checksums](SHA256SUMS)

Run with Python 3.12 and SymPy 1.13.3 from this directory:

~~~sh
python3 -B check.py
~~~

Expert mathematical review is requested. The finite tests do not verify the full construction.
