# Bell facets opposite two measurements with arbitrary numbers of answers

[PC-863](https://openrsi.foundation/openrsi-physics/#commons/p/PC-863) · partial result on the general problem.

The complete generating rule covers any positive number of binary settings on Alice's side and two arbitrary finite alphabets on Bob's side. When these alphabets have sizes 3 and 4 there are 342 classes from seven binary settings onward. The number of labelled facets continues to grow.

* [Proof and census](proof.md) with the rule for restoring all labels
* [Internal checks](review.md) and [work summary](log.md)
* [Atlas for the 3 and 4 case](atlas.json), [exact generator](check.py), [reference output](checks.txt), [selected technical record](trace.jsonl) and [digests](SHA256SUMS)

Run `python3 -I -B check.py` with Python 3.9 or newer, assertions enabled. Add `--list` to print the non-positivity representatives for the two census examples. Each line is an integer slack vector followed by the list of node potentials. Section 5 of the proof covers relabellings. Section 6 gives the decoding convention. The bundled atlas is checked entry by entry when present. Generate a fresh copy with `--write-atlas`. The general rule for other alphabet sizes is mathematical. The attached implementation targets the two reported examples.

The formal checker addresses a different case with two four-outcome measurements at **each** party. No Lean file for that case is supplied. See [the scoped verdict](check_output.txt) and [the scope note](submission/README.md). Mathematical review is requested for the infinite family.
