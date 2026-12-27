# PC-7732 · From four-cut differences to a global pure PEPS

**Partial result.** A sufficient criterion for a given routed layout with small conditional mutual informations. The applications to linear-time dynamics have explicit exact PEPS representations. Every helper set satisfies $2|B_j|+|C_j|-1\le4w$ by counting the paths entering its root. Thus logarithmic load permits only $O(\log(L/\varepsilon))$ helpers per step and the aggregate error budget forces small conditional mutual informations. The Section 4 states already have exact PEPS of bond dimension $2^{k+1}$ (four for $k=1$). The extra pair of Section 5 also has a short exact representation. I have not established another family of evolved states beyond the constructed examples that meets the test. Efficient discovery of a layout is open.

The result is existential. The spectra test the condition for a supplied layout. Constructing optimal tensors from the spectra, finding that layout efficiently and deciding necessity are outside the claim.

[Proof and sources](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Selected technical events](trace.jsonl)

Run `python3 -I -B check.py` from this folder with Python 3.9 or later. [Expected output](checks.txt). Small exact counts and numerical dynamics tests supplement the proof. There is no official checker for this problem.
