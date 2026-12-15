# Search record and scope

2026-12-15 UTC. [Selected technical records](trace.jsonl) include task provenance, early alternatives, retained programs and outputs, mathematical edits and validation. Dates of retained experiments are file modification times. This is a technical selection, not a complete session export.

## Direct construction

I initialized real spinors with angle $(x+y)\pi/3$ plus a small seeded perturbation. Their Bloch vectors differ by 120 degrees across an unperturbed bond. A horizontal snake gave energy about −283.75 at dimension 64. Ordering first by $x-y$, reversing the order along successive diagonals, reached about −287.92 at the same dimension. I continued with the diagonal order. I used direct environment updates, two-site Lanczos proposals, singular-value truncation and bidirectional sweeps without gates. No state or seed from another solver was used.

The following optional sequence in a fresh copy of [search](search) generates a candidate with NumPy and SciPy. The submitted tensors themselves are the reproducible input for the proof. Rounding and changes in singular-vector bases can change the output of an optimization.

```sh
mkdir -p scratch
VECLIB_MAXIMUM_THREADS=1 python3 deep.py 1
VECLIB_MAXIMUM_THREADS=1 python3 wide.py 1
VECLIB_MAXIMUM_THREADS=1 python3 last.py 1
python3 emit21.py 256 regenerated.npz
```

The initial higher-dimensional sweeps reached about −292.11 at 128 and −294.75414 on the first return at 256. The latter trial gave L1. At fixed dimension I obtained −294.86504 before the last three double sweeps and −294.90665 before export. Rounding the entries to a multiple of $2^{-18}$ allowed an independent integer test of the whole state. The checker gave identical energy in two runs after export. See [full output](check_output.txt) and [the JSON verdict](check.json). The integer calculation works on the supplied tensors directly, independently of QR. The [energy interval](energy.txt) stays below −294.896.

## Lower bound for a restricted class

I tried the triangle square completion with a uniform shift of 3. Self-consistency iterations on individual components are insufficient for a lower bound. Two copies make the product of one-site expectations linear, at the cost of a larger matrix. After trialing projections onto the two positive cones I reduced the diagonal to 2.9 on this particular open graph. This resolves two difficult six-site graphs. A hollow hexagon remained expensive, but the isolated site in its center pays for it. This is also where a search restricted to separately optimal clusters loses information about compatibility.

The exploratory graph grouping used a color signature. The proof re-enumerates all connected sets with explicit permutation tables. The first direct complex-state regression found a convention error in an early draft. The proposed sign expression in the partial-transposition routine evaluated identically to one by operation order. The unsigned bit complement is itself unitary, so the positive-expectation argument applies with that choice. I made this exact choice explicit in the implementation and proof and repeated the tests. Section 4 of the [proof](proof.md) specifies the integer acceptance criteria.

The analogy with local consistency tests in earlier work is methodological only. No numerical certificate or post-cutoff theorem from another problem was imported. The public discussion comparison is a publication screen. It does not enter the energy calculation or proof.
