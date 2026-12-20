# PC-90208 · Finite termination for commuting chains

For a commuting interaction in the problem's class, the error becomes zero by level 2 + d ceil(2/m), where m is the smallest positive bond eigenvalue. The worst-case scale d/m is necessary up to constants. With several recurrent vacua, a finite graph criterion determines whether the hierarchy reaches the periodic liminf gap.

- [Proof, references and definitions](proof.md)
- [Comparison and internal review](review.md)
- [Technical log](log.md) and [selected record](trace.jsonl)

Run `python3 -I -B check.py` with standard-library Python 3 and compare with [check.txt](check.txt). Run `shasum -a 256 -c SHA256SUMS` for integrity. The program checks finite examples. The general theorem is presented as a written argument for expert review.
