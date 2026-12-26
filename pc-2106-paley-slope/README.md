# PC-2106 · A strict integer threshold test and an obstruction to cubic suppression for qutrit residue codes of length 5 modulo 12

**Proposed partial result.** The complementary congruence class of prime lengths p = 5 modulo 12. The extension determines the small-noise test at each such length and rules out a zero slope on a subfamily.

For every prime $p\equiv5\pmod{12}$, success at zero is positive and the output slope is $2p(T/b)^2$ for two explicit integer spin sums with $b\ne0$. Thus equality to one is impossible and a positive threshold is equivalent to $2pT^2<b^2$. Fourier symmetry and inversion fix the two-site even amplitude matrix up to scale. If $(p-1)/4$ is a positive power of an odd prime, grouping configurations into multiplicative orbits gives a nonzero residue for $T$, excluding cubic suppression. For $p=53$ the residue modulo 13 is 7.

I found no earlier submission indexed to PC-2106. The original existence question is already answered affirmatively for lengths 11 modulo 12 by Prakash and Zurel, arXiv:2612.22713, Theorem 2 and its application to the quadratic residue family. No credit for that result is requested. Zurel, Jana and de Silva provide the protocol and finite examples.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002106/) · [Proof and sources](proof.md) · [Internal review](review.md).

The infinitude of improving primes in the complementary class is not settled. The test can take exponential time. Nonzero slope alone does not decide whether length 53 improves the input.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
