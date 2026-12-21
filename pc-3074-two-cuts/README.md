# PC-3074 · Two cuts for the AKLT tower

Read [the proof](submission/proof.md) for the formula and representative construction. The term "range" counts individual spins. See [internal checks](review.md) for comparisons and scope.

Run `python3 -B check.py` using Python 3.9 or later with no extra dependencies. Compare with [checks.txt](checks.txt). An optional positive integer argument sets the last range. The calculation uses the rational gauge of the virtual letters and both real sectors. In the script, parity 0 means a start at site 1 or another odd site. For the additional checks in [trace.jsonl](trace.jsonl), the short-chain stress test's script is work/full.py, the range-three script is work/direct3.py, both run from a directory with this check.py at pack/pc-3074/check.py. The modular script is standalone JavaScript.

[check_output.txt](check_output.txt) is the [benchmark](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) wrapper output. There is no Solution.lean for the previously studied one-site periodic milestone. Written review is requested.

[Development index](log.md) · [Checksums of the other eight files](SHA256SUMS).
