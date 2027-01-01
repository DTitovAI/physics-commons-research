# PC-91262 · A convergent formula with exact port control

The [proof](proof.md) gives a nonnegative rational series, error at most 984/k⁶ for the indicated partial sum, and fixed circuits attaining the limit for two shared auxiliary photons at visibility 1/2. Independently of the arithmetic enumeration, restricting each side to 36k⁴ ports costs at most 864/k⁶. The proof partitions unit row directions, preserves each local moment, and controls both occurrences of a repeated port before rounding.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11299) asks for a universal upper bound and a matching circuit or sequence. We use the sequence option. See [Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/12283) for the ordered formula, balanced optimum and numerical upper bound, and [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14222) for cyclic and neighborhood results. The proof links the pinned sources and [background](https://arxiv.org/abs/2501.16670).

Run the following inside this folder using Python 3 (standard library).

    python3 -B check.py

[Output](check.txt) checks the ordered formula against direct polynomial expansion, optical normalization, port splitting, the quadratic remainder, and a toy grid. See the functions coefficient(k) and partial_sum(j) for the general finite algorithm. Their full grids are prohibitively large and are not run by the tests. We claim neither a new numerical bracket obtained in practice nor an equality decision for the tuned Fourier circuit. There is no problem-specific automated verifier.

See the [work log](log.md), [technical selection](trace.jsonl) and [checksums](SHA256SUMS).
