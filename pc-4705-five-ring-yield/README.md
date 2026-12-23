# PC-4705 · A five-ring SSH filter with a certified yield advantage under both resonance and gap errors

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004705/) · [Proof](proof.md) · [Internal review](review.md)

The existential construction and matched comparison for a specified add-drop filter in linear coupled-mode theory. Five physical rings, four real links, common losses and ports, identical full nominal complex transfer, independent frequency and gap errors and no tuning.

In units of the first side splitting take side splittings 1 and 4/3, central couplings 0.9 and 1.2, intrinsic amplitude decay 0.00001 and total external decay 0.01. Add independent uniform detunings in $[-0.005,0.005]$ and independently multiply each coupling by a uniform factor in $[0.99,1.01]$. Require drop power at least 90% at the carrier and at most 0.36% at each of four prescribed stop frequencies. The SSH interface passes with probability greater than 50.6%. Every inequivalent matched all-resonant four-link tree passes with probability below 46.3%, including a compact dark-mode fork below 43.0%. A detuned conventional star is below 31.5%. The stop conditions hold throughout the error box. The guaranteed yield gap exceeds 4.3 percentage points even against the strongest resonant control bound.

Classify minimal resonant trees from their visible side poles, control the stop resolvents and cancel even orders of the side self-energy at the carrier by sublattice symmetry. The split intensities of the interface mode give a better detuning average after bounding the odd tail.

[QingyunQian, submission 3052](https://github.com/OpenRSI-Foundation/physics-commons/issues/3052) compared a five-ring interface to a matched star. It reported 16/16 versus 6/16 above its 95% carrier target for discrete hopping errors and near equality in its added resonance-offset test. This design uses a different transfer and process. It also includes a conventional, exactly pinned fork and exhausts the resonant matched trees. These are new bounds under a new simultaneous specification.

[Leykam and Yuan](https://arxiv.org/abs/2007.11807) · [Frequency dimensions](https://arxiv.org/abs/2105.04069) · [Theta cavity](https://arxiv.org/abs/2607.09915) · [Synthetic SSH](https://arxiv.org/abs/2609.21440)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact rational checks of the scalar bounds and separate direct matrix tests of the common response, common shifts, all 512 corners and 60,000 random realizations per layout passed.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
