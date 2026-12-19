# PC-90455 · Nine tangent lines

Partial result for [the public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90455). At the requested radius no cone with sine of half-angle 0.000005 about any undirected axis can contain five directions. With sine 0.0045 it cannot contain six. A separate strict local maximum at radius about 0.61196307717413 is certified near Yu's example. The eight-ring radius is larger.

[Proof](proof.md) · [Sources and checks](review.md) · [Witness](witness.json) · [Output](checks.txt) · [Work log](log.md) · [Technical events](trace.jsonl) · [Hashes](SHA256SUMS).

Run from this directory, with assertions enabled. Tested with Python 3.12.14. Only the second and third commands require NumPy (tested with 2.2.6). The inverses proposed numerically are checked with rational arithmetic. Very different numerical libraries could cause these sufficient tests to stop.

    python3 -B parallel.py
    python3 -B certify.py
    python3 -B controls.py

Optional regeneration from [the attributed integer seed](input.txt) with mpmath 1.3.0 and NumPy, in a **copy** of the directory because it rewrites witness.json. Run the exact checks again after regeneration.

    python3 -B refine.py

Optional numerical exploration, with SciPy 1.16.3 for the diagnostic and C++17 for the multistart search. Neither is required for verification. Compiler and random-library details affect the search.

    python3 -B explore.py input.txt
    clang++ -O3 -std=c++17 search.cpp -o search
    ./search 106551 48000 .79 best.txt input.txt
