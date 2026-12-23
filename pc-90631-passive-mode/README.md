# PC-90631 · A passive auxiliary mode proves the minimum-purification conjecture for Gaussian extensions

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090631/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem. This concerns the auxiliary mode count inside Gaussian purifications, Conjecture 2 in Windt et al., §6.1. The comparison with arbitrary purifications (Conjecture 1, PC-90630) remains open here.

For every finite-energy bosonic Gaussian marginal on $N_A+N_B$ modes, $\inf_{a,b\ge0} F_{a,b}=F_{N_A,N_B}$ and the latter is attained at a finite covariance. More strongly, every feasible finite total budget admits a minimizing split with $a\le N_A$ and $b\le N_B$. Section 5 gives a companion count result for finite fermionic Gaussian states with mode restrictions.

Minimize over all splits within the given budget and break ties by total count. If one auxiliary is oversized, a real dimension count finds a mode in it that is passive in the thermal basis of that side. Moving it to the opposite auxiliary strictly lowers the entropy by interlacing, unless it is a pure factor that can be removed. Local normalization of the auxiliary covariances gives compactness at fixed split.

The question was proposed in [issue 5029](https://github.com/OpenRSI-Foundation/physics-commons/issues/5029). No earlier solution of this card was found in the comparison.

[Windt et al., §6.1, Conjecture 2 and Table 6](https://scipost.org/10.21468/SciPostPhys.10.3.066) · [preprint](https://arxiv.org/abs/2009.11884) · [Weedbrook et al.](https://arxiv.org/abs/1110.3234) · [Hackl and Bianchi](https://arxiv.org/abs/2010.15518) · [Camargo et al.](https://arxiv.org/abs/2009.11881) · [Gao and Adesso](https://arxiv.org/abs/2611.33955) · [Adesso](https://arxiv.org/abs/2608.01909)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact tests cover 81 bosonic and 81 fermionic cases, including degeneracy and a counterexample to arbitrary mode transfer.

The exact small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
