# Technical work log · 2027-01-01 UTC

[PC-91695 · Fifteen T states with unequal errors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91695) · [Xiaotian Li, problem proposal #16489](https://github.com/OpenRSI-Foundation/physics-commons/issues/16489) · [Yang, S2.1 and S4](https://arxiv.org/abs/2612.45627) · [Gao, Yuan and Yao, Supplement XIV N1, N2 and N9](https://arxiv.org/abs/2612.10263) · [Balada Gaggioli and Mareček, background](https://arxiv.org/abs/2610.31115)

1. Compare joint bad and good masses at the extremal orbit. Reverse the criterion by a small admixture, using the unique maximizing orbit and a uniform estimate near zero rates.
2. Resolve input pairs by fault parity. Track the mean removed weight in the remaining linear tilt. Use the marked Pauli equation on a small set of sites and the probability of a low outside weight.
3. Start from the column syndrome and allow the two slices to interfere. First test proper shortened supports, then include all fifteen columns and check the RM rule directly. Rebuilt the final program with a second optimization setting and undefined-behavior checks. Its stdout matched.
4. Test the scope with a length-twelve self-dual code, including the two signed enumerators. The example escapes the reductions but fails the comparison for improvement already on single faults. The general higher-dimensional stratum remains.

The [technical selection](trace.jsonl) contains UTC-stamped research notes and source comparisons made during the work, snapshots, recorded verification inputs, outputs and exit codes. This is a partial technical record. It omits personal data, some tool calls and intermediate calculations. Times identify recordings, not priority dates. Early notes and drafts can contain errors or superseded trials. Use the final files for verification. The catalog specifies expert review and lists no checking program for this problem.

## Revision · 2027-01-02 06:28 UTC

Added explicit attribution to #18640 inside the proof and README as well as the issue (#19728). Rebuilt the C++17 test with optimization and assertions enabled. The output for 5,301,093,920 cases agrees with check.txt. N9 remains an external input to §9. The technical selection covers the original work. This entry summarizes the revision prepared with OpenAI Codex.
