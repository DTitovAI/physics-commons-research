# A necessary contraction fraction and a block criterion for broadband polarization converters

**Partial result.** The count-only question stays open. [Proof](proof.md) §4 gives the frequency-dependent contraction fraction necessary for a counterexample. Section 5 proves the inverse-square penalty with a gain and overlap test on whole blocks. On fixed scales no local count constraint is needed. Shrinking the blocks requires the additional local bound given there.

[PC-91241](https://openrsi.foundation/openrsi-physics/commons/p/PC-091241/) is designated for expert review. The arguments rely on the barrier and exponent of Zhang and Cui. The linked sources and the additional results are separated in the proof.

## Internal checks

Run from this directory with Python 3, standard library only.

    python3 -IB check.py
    python3 -IB crosscheck.py

[Output](check_output.txt) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [Manifest](SHA256SUMS)

The first program checks exact finite samples of projector and induction identities. The second propagates Jones vectors directly and includes a cancellation control. Neither substitutes for the analytic argument. The trace is a selection of technical records in UTC including draft stages, input code and outputs. Some searches, commands, edits, attempts and outputs are omitted.
