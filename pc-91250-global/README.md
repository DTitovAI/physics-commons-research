# PC-91250 · global fan isolation at small sizes

[Proof](proof.md) · [Record](log.md) · [Recorded output](check_output.txt) · [Source problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091250/)

This partial result proves global uniqueness at every size from 3 to 6 and improves the sufficient very-large-size threshold from the earlier [#12098](https://github.com/OpenRSI-Foundation/physics-commons/issues/12098). The bound on tip lengths in Section 2 is analytic at all sizes.

Use strict binary64 arithmetic with round-to-nearest and assertions enabled. Compile in this directory, with a fresh executable name. Python 3.9 or later suffices for the local test.

    c++ -std=c++17 -O3 -ffp-contract=off -fno-fast-math global.cpp -o fancheck
    ./fancheck
    python3 -I -B local.py
    python3 -I -B crosscheck.py

The first stage covers the weight faces after the analytic exclusion of tiny weights. The second proves exactly one zero inside each common local window. Both are required. The last script is a separate diagnostic using explicit interlacing and random weights. The certificate does not rely on those samples. The included checks are internal. The catalog specifies expert verification.

The selected UTC events in trace.jsonl include sources, attempts, technical notes, code snapshots and test outputs. This is a partial technical record. Some exploratory steps, searches, tool calls, edits and outputs are omitted. SHA256SUMS covers the other files in the directory.
