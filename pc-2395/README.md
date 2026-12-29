# PC-2395 · When can an exciton spectrum identify the upper valence band of ZnO?

**Partial result.** In the model in [Sections 1–4](proof.md), one independent hole-symmetry tag on either of the first two excited pairs fixes the sign of the electronic splitting. Even without such a tag, the order with a 9 upper band requires a 1s binding difference above 11.943 meV at the stated tolerance. The bound is sharp for the eight-input inverse problem. Neither an independent binding bound nor the required tag is supplied by this analysis. Two concrete examples show why the distinction matters.

* [Proof and numerical examples](proof.md)
* [Four-wave mixing, a consistency test on the drawing and a phase ambiguity](optics.md)
* [Inputs and prior work](sources.md) and [internal adversarial checks](review.md)
* [Run output](checks.txt), [work log](log.md), [selected technical record](trace.jsonl) and [file digests](SHA256SUMS)

From this directory, run the first three commands with standard Python 3.9 or later. The last two were tested with Python 3.12, NumPy 2.3.5 and, for the last, pdfplumber 0.11.9. Use normal assertions. The last command needs the exact file [H in the source list](sources.md), obtained separately under the repository terms.

```sh
python3 -B check.py
python3 -B limits.py
python3 -B witness.py
python3 -B crosscheck.py
python3 -B figures.py path/to/JAP111-9_093522.pdf
```

The calculations do not contact a server. Different PDF conversions can change path order and are deliberately rejected. The publication package includes no article copies or figures.
