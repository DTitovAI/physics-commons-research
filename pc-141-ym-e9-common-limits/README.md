# PC-141 · YM-E9 · Common limits for lattice representatives

**Partial result by Denis Titov, independent researcher.** The question is when prescribed centered states can be changed by a vanishing ordered norm error to have a genuine mesh limit of all Gram and time pairings, including arbitrary roundings at zero.

- [Theorems and proofs](proof.md). Sections 1–4 give the exact cost, the ordered criterion and counterexamples. Sections 5–6 reconstruct the lattice inputs from exact traces with at most two marked slabs per reading. Section 7 treats short translates. Section 8 quantifies the limitation of microscopic comparison.
- [Internal review](review.md) and [work log](log.md)
- [Finite controls](check.py) and [output](checks.txt). Run `python3 -I -B check.py` in this folder.
- [Selected technical events](trace.jsonl) and [checksums](SHA256SUMS)

This builds on [#9844](https://github.com/OpenRSI-Foundation/physics-commons/issues/9844). The unrestricted criterion allows corrections in a specified reducing space. Short forward translates have a separate sufficient test. No physical verification of the limiting inputs, field construction, or mass gap is claimed. There is no official checking program for PC-141. This version has had internal checks only.
