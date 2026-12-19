# PC-90399 · Eleven spin-control witnesses

Denis Titov · Independent researcher

The [table and proof](proof.md) give every waveform link and the additional continuum proof. Eight pulses are matched to v1.1 on duration and slice count. Three more extend the time and energy range of the eight pulses in issue 3569. [Credit and internal review](review.md) detail the source of the seeds. The results cover the specified improvement criterion. No global optimum is claimed.

## Reproduce

Use Python 3.12 with NumPy 2.4.2 for the upstream test and python-flint 0.8.0 for the extra certificate. Run the following from this folder. Substitute the path to a local copy of [Jiachen Tu's release](https://github.com/JiachenTu/physics-commons-su2-slice-selective/tree/42238be85a8a09bf992f4ee2364ffdc8175ff077) at commit 42238be85a8a09bf992f4ee2364ffdc8175ff077.

    python3 -B verify.py PATH_TO_UPSTREAM_CHECKOUT
    python3 -B check.py

The first compares three upstream hashes and calls the author's program eleven times. Its JSON output is in [check_output.txt](check_output.txt). The second is self-contained except for python-flint. It uses exact decimal input and directed enclosures, with the result in [checks.txt](checks.txt). Assertions must be enabled.

## Optional search

To rerun an optimization, copy only [search.py](search.py) and [grad.cpp](grad.cpp) to an empty scratch folder. Use SciPy 1.16.3 and NumPy 2.4.2 plus a C++17 compiler. The search downloads the pinned summary and starting pulse if missing. It writes a new candidate, so keep it separate from the witnesses.

    python3 -B search.py rx180_T40

For matched rows use the filename without the suffix _opt.json. To repeat the additional searches, place copies of the matched files rx90_T30_opt.json, rx180_T40_opt.json and rx180_T42_opt.json in that scratch directory. Then run

    python3 -B search.py refine rx90_T29.375
    python3 -B search.py refine rx180_T33.25
    python3 -B search.py refine rx180_T42N512

For the time and energy comparison use [compare.py](compare.py) with the path to the folder containing the eight original JSON files in the [pinned issue 3569 materials](https://github.com/hmyuuu/OP/tree/7b4e85fa7b02f749cbf7d56aa8266948f8b33d4b/problems/PC-090399-su2-slice-selective-pulses).

    python3 -B compare.py PATH_TO_3569_PULSE_FOLDER

 Floating optimizers can follow different paths on different platforms. The submitted files fix the answer.

[Development notes](log.md) · [Selected technical record](trace.jsonl) · [File digests](SHA256SUMS)
