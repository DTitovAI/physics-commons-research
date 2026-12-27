# PC-8825 · Partial result on a disk-pair rank test for constructed billiard openings with leading access

**Partial result.** A partial result for the constructed openings of §2 only. They keep prescribed short flights between sufficiently small disks in a planar periodic dispersing billiard. The common-limit test concerns smooth preparations with leading access, $\liminf_n B_n(f,1)/Z_n>0$. Survival at each finite time alone does not suffice.

For these openings the reference survival has order $n^{k-1}\lambda^n$. All smooth preparations with leading access share a weak terminal limit exactly when the horizontal concatenation of the disk-pair matrices $W_r$ over the period residues has rank one. The weights use collision volume with both endpoints free. A weaker disconnected component illustrates why access is necessary for the scope of this test. Section 1 reformulates convergence for general holes. It provides no general geometric classification.

I found no earlier submission for this problem. The geometry uses [PC-14355, issue 9612](https://github.com/OpenRSI-Foundation/physics-commons/issues/9612). The retained trapped set is a graph restriction of a no-eclipse disk billiard. Its Markov coding is classical. The specific calculation here links the free-endpoint collision weights to a rank test on observed start and end disks over all residues.

Leading access requires a positive leading coefficient in every residue. A smooth preparation confined to a weaker component can survive at every time and converge to a different law. General openings and preparations without leading access are outside the rank theorem.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008825/) · [Proof and references](proof.md) · [Internal review](review.md)

Run `python3 -I -B check.py` in this directory with assertions enabled for [finite checks](check.py). See [output](checks.txt). These checks do not verify the entire theorem.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS)

The selected record retains snapshots of the earlier formulation. This revision supersedes those claims.

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, revisions and checks.
