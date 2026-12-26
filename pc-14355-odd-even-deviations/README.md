# PC-14355 · A sparse-recurrence Sinai billiard with no single rate for a closed absolute-deviation event

**Proposed full solution.** The universal limit question for the closed two-sided event in PC-14355, with the threshold strictly below an attainable absolute deviation.

A smooth finite-horizon example satisfying sparse recurrence has a Lipschitz observable for which the odd exponential rate is exactly $h_*-\log 4$ and the even lower limit is strictly larger. All event probabilities are positive. Four choices at each collision in a two-phase subsystem produce the lower tail on odd blocks. A positive distance penalty excludes even ties almost surely. A separate regular orbit keeps the opposite tail strictly feasible but exponentially rarer. The proposed entropy expression equals the odd rate, including when nonergodic competitors are allowed.

I found no earlier submission indexed to PC-14355. Demers asks about large-deviation estimates broadly. The precise rate tested here comes from the card. The proof uses the dynamical-ball bounds of Baladi and Demers.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014355/) · [Proof and sources](proof.md) · [Internal review](review.md).

This is a negative answer for the stated threshold convention. One side is at an endpoint of the invariant averages. Thresholds strictly interior on both sides and a general large-deviation principle are left open. The proof is independent of the geometric pressure argument for PC-14353.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
