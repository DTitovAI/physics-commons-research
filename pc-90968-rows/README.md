# A 0.000014 radius saving with a connected FCC core and a fixed-translation theorem

Denis Titov · [PC-90968 · Mean shadow radius of connected dust aggregates](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90968)

Yes. For every $N$ with $R_N\ge300$ there is a connected unit-ball packing with all centers in radius $T=R_N-0.000014$, so $r_N\le T+1$. Its centers inside radius $T-2$ coincide with a translated FCC lattice, and for all sufficiently large $N$ any prescribed translate works.

Four upper-layer constraints determine the allowed depth interval. Choosing one of three row classes preserves contacts. Integrating the depth interval gives the explicit finite constant. A smoothed count proves the fixed-translation version.

Zhang and Cui [#8659](https://github.com/OpenRSI-Foundation/physics-commons/issues/8659) supplied the comparator and averaging idea. Soga [#9865](https://github.com/OpenRSI-Foundation/physics-commons/issues/9865) already answered yes with a radius saving of 1e-9 for some translation at the same finite threshold. I use his two-for-one vacancy geometry, pack vacancies along rows in eight patches, improve the guaranteed saving by a factor of 14,000 and give a uniform count for a prescribed interior.

The threshold 300 guarantees some translate. The all-translation statement has an asymptotic threshold. No optimal saving or exact second term is claimed.

## Materials and checks

[Proof](proof.md) · [Work log](log.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -B check.py` with Python 3.9 or newer in this directory and compare with [check.txt](check.txt). Only the standard library is needed. The tests are finite diagnostics. There is no official checker for this expert problem.

## Sources

[PC-90968 · Mean shadow radius of connected dust aggregates](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90968) · [Zhang and Cui](https://github.com/DelicateNorman/dust-shadow/blob/86766e513609289c52b9fffb988348e38ad8add4/proof.md) · [Soga](https://github.com/gawakkyu0603-bit/physics/blob/8a4d600a0e9b2eb9fa820b8393968994daf04327/OpenRSI-Physics/physics-commons-pc90968/solution.md) · [Schürmann, qualitative background](https://arxiv.org/abs/math/0506200)

OpenAI Codex (GPT-6 family) assisted with the proofs, tests and drafting. Selected technical events with UTC timestamps, source comparisons, proof drafts, check inputs and outputs. This is a partial research record. It does not include every search or tool call.
