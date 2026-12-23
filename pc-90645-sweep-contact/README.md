# PC-90645 · A 10^-4 threshold lower bound for a bcc Sweep rule by mass-ordered contacts

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090645/) · [Proof](proof.md) · [Internal review](review.md)

Milestone 1 in full for the three-dimensional bcc toric code with perfect syndrome measurements, independent Z face faults, sweep direction (1,1,1), the join-cone rule of Section 1 and ceil(3L) simultaneous updates. No claim of a sharp value or of the 10^-3 milestone.

I obtain p_th ≥ 10^-4. For p ≤ 10^-4 the probability of timeout or a homologically nontrivial residual is at most O(L³) exp(−floor(L/100)/200). A live group of m faulty faces at tick t must satisfy t ≤ 3m − 2, and a singleton is removed after one update. This forces increasing minimum component sizes in a geometrically ordered tree of contacts.

I charge each potential link at its first geometric shell. Dropping completed sizes in a rooted-tree series leaves a positive exponential moment. The tree enumeration is also used in my parallel PC-90635 work. The local rule, lifted geometry, mass test, series subtraction and infinite tail here are specific to Sweep.

[Proposal #5041](https://github.com/OpenRSI-Foundation/physics-commons/issues/5041) by Yue Ma. I found no earlier Commons solution under this number. I use the Sweep framework of Kubica and Preskill. The problem evaluates their separated-chunk bound at about 3.5 × 10^-16.

[Kubica and Preskill](https://arxiv.org/abs/1809.10145) · [Vasmer, Browne and Kubica](https://arxiv.org/abs/2004.07247) · [Ray, Laflamme and Kubica](https://arxiv.org/abs/2304.03240)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script enumerates all 63 nonempty even outgoing stars, checks 50,232 middle-rooted contact triples both on the cover and with periods, and certifies the first 40 stages by rational and integer arithmetic.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
