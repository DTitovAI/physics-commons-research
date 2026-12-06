# Research log, 6 December 2026

Denis Titov, independent researcher. Research assistance by autonomous OpenAI Codex (GPT-6). This activity summary and the linked commands omit private paths, account details and any restricted source files.

## Scope and literature

Consulted the public Problem 6 listing, existing issue titles and the official OpenPhysics-Bench specification and validator at revision 7faa330. The dated literature used is linked in README. Search results also surfaced undated or newer web pages. No post-cutoff result, code or table was used for the construction, proof or control. This is an independent Physics Commons submission.

## Control

The conventional five-qubit code with r0 equal to 6547/10000 passed the unmodified checker with level A, milestone L1 and raw score -0.6547. Ran python3 -I "$CHECK" "$PWD/submission". The calculation did not find a lower threshold.

## Enumeration

Compiled enum.cpp and allroots.cpp using c++ -std=c++17 -O3. Ran the fixed-root enumeration through eight inputs and the all-output enumeration through nine. No violation in 120,732,308 and 2,120,982,414 respective cases. Recompilation in a fresh directory reproduced both stdout files byte for byte. See README for the command sequence.

## Independent checks

Ran python3 -I crosscheck.py. Burnside counts agreed at each size. The largest observed normalized component error in the 17 dense examples was below 2.2e-15. Ran python3 -I equality.py to cover all nontrivial corner equalities. Four assignments per output after fixing Z, at both sizes five and nine. Verified a rank-one five versus five cut and two wheel isomorphisms. Details and limitations in proof.md.
