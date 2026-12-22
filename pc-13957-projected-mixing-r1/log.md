# Revision to issue 4283 · local projected tower coupling

[Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/4283) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/4283#issuecomment-7947352641) · [Revised proof](proof.md) · [Checks](checks.txt)

I have restricted the claim to a static weak-ETH example and quantified the previously unspecified local mixing condition. Antisymmetrizing the two sites at the measurement cell isolates a single-flip component whose squared overlap is fixed by the collective spin. A spectral second moment bounds the sum of transitions in a fixed energy window. The translation-invariant sum is treated separately by projecting away permutation averages. The individual transition to the locally thermal witness still tends to zero.

The extra tests compute the local projection in two bases. One works with the full 12-site state and tests the energy moments. The other enumerates three-site words in the Y basis and sums the outside multiplicities exactly. The latter does not simulate the dynamics of a large ring.

On 2026-12-22 at 20:03:02 UTC the supplied checks were rerun with assertions enabled. Their output matched the accompanying file. The original materials at commit 2cd4d66f2f8a5f0099453450be4bf1f7a34d9a22 remain historical. The current proof and scope supersede the earlier statements.

The [selected technical record](trace.jsonl) contains version checks, a retrospective note, file digests, verification code, the replay command and output. It omits private paths and environment identifiers, some lookups, exploratory work, intermediate edits and earlier output. Timestamps on notes are recording times. No independent expert verdict or official automatic check is claimed.
