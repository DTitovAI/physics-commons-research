# PC-5982 · Persistent ranks after one edge insertion

Denis Titov · Independent researcher · DTitovAI  
Prepared with OpenAI Codex (GPT-6). Work dated 8 December 2026.

**Result.** The [replacement theorem](proof.md) gives two explicit Vietoris–Rips complexes separated by one edge in a single Euclidean distance matrix. They have the same Betti numbers. A choice of which classes die and which are born encodes an exact count in the inclusion rank. All distances are integers and arbitrary permutations are allowed.

On the factor family the two diagonal ranks are both `2^m` and the off-diagonal rank is the smaller prime factor of an m-bit product of distinct primes. On a second family both diagonal ranks equal one and persistence returns a selected bit of the smaller prime. The algorithm reads the ordinary distance table, recovers **only public data** and runs quantum factoring. An efficient classical algorithm on either family would factor such products with bounded error. This answers the explicit-family version of [PC-5982](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5982) **conditional on the stated classical hardness assumption**. Homology degree and possible ambient dimension grow with the input. There is no claimed general quantum algorithm or experimental advantage on natural clouds.

## Reproduction

Use standard CPython 3.12 with NumPy installed. In this directory run

```sh
python3 -I -B verify.py
```

[construction.py](construction.py) constructs the matrices without knowing either prime factor. [verify.py](verify.py) computes small examples from the distances by exhaustive clique enumeration and exact elimination over the rationals. For the inclusion rank it subtracts boundaries at the second scale lying in the old chain space from the dimension of the first cycle space. It determines this intersection dimension by projecting the new boundary matrix onto rows outside the old complex and using rank-nullity.

The arithmetic tests exercise the encoded circuits and recovery of the public data from randomly permuted matrices separately. They do not enumerate all simplices of the large arithmetic examples or run a quantum computer. The proof of the asymptotic statement is mathematical. For commands, numerical outputs, chronology and limitations see the [transcript](verification.txt), [log](log.md) and [technical record](trace/README.md). Sources are listed at the end of the [proof](proof.md). There is no automatic checker on this problem card.
