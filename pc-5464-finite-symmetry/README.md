# Interacting flux indices for finite groups, including nonabelian ones

Denis Titov · Independent researcher · [PC-5464](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5464)

**Partial result.** For the one-dimensional shift representatives in the [proof](proof.md), assemble the free irreducible windings into a virtual character. Spectators carry the regular representation of a finite quotient. At particle number $1+n$ only the values on elements whose image has order dividing $n$ survive. Equality there is necessary even without locality. It is sufficient by bounded-range interactions on all sufficiently large rings with every active type represented. In the absence of some types the stated sufficiency adds them as identical idle active copies. No such addition is needed when each type already occurs.

The [margin estimate](margin.md) gives sharp order $1/L$ for a change of free indices within the extra class preserving every spectator count. It concerns the smallest singular value. This is a finite-size point-gap equivalence, without a positive uniform thermodynamic margin. A general classification outside the specified endpoint family is open.

## Prior work and dependency

The setting follows [Shiozaki](https://arxiv.org/abs/2509.06879) on intrinsic point gaps, [Kawabata, Shiozaki and Ryu](https://arxiv.org/abs/2202.02548) on the many-body invariant and [Yoshida and Hatsugai](https://arxiv.org/abs/2205.09333) on a symmetry-dependent reduction.

The cyclic construction in submission 1500 is known to us through [Zhang and Cui's public review #1514](https://github.com/OpenRSI-Foundation/physics-commons/issues/1514). The original issue and report returned HTTP 404 on our direct checks. The review describes the active offset, the exterior coefficient, the reflecting construction and the shared-spectator norm estimate. It supplies the finite abelian extension, removal of the spare hypothesis in that setting and the count-preserving twist test. We credit those ingredients to the earlier work and review. We make no claim to have verified the unavailable original.

Our changes are an integral prime separation in a nonabelian representation ring, local intertwiners in place of permutations of abelian labels, a common phase for generally noncommuting returns, and bounded spatial regrouping to implement arbitrary virtual differences with the stated orbital content. We give the arguments in full. This is not a claim of priority beyond the sources we could check.

## Checks

Run `python3 -B check.py` with the standard library. See [output](checks.txt), [work log](log.md), [technical selection](trace.jsonl) and [checksums](SHA256SUMS). Expert mathematical assessment is requested. No external verdict is claimed.
