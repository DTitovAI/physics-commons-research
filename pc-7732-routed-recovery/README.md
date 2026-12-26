# PC-7732 · From four-cut differences to a global pure PEPS

**Proposed full solution to the sufficient-condition question.** Compute a conditional mutual information at each step of a nested family of cuts. Charge one lattice wire for every new output and two for every helper. The sum of recovery errors and the maximum simultaneous load certify a single normalized PEPS at the requested global vector accuracy. The condition works for bounded autonomous dynamics at time πL/2, including a strict length law with exponential chain cost in every ordering.

The result is existential. The spectra test the condition for a supplied layout. Constructing optimal tensors from the spectra, finding that layout efficiently and deciding necessity are outside the claim.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later. [Expected output](checks.txt). Small exact counts and numerical dynamics tests supplement the proof. There is no official checker for this problem.
