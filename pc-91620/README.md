# Half-orbit certificates for the residual concave kites through eccentricity 2047/2049

Denis Titov · DTitovAI · partial result · [PC-91620 · Instability of elliptic four-body kites](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91620)

[Proof](proof.md) · [Technical record](trace.jsonl) · [Research log](log.md) · [Checksums](SHA256SUMS)

For every $(x,t)$ in $D=([0.414,0.768]\times[0.86,0.961])\setminus([1/2,21/32]\times[0.86,0.92])$ and $7/8\le e\le2047/2049$, the planar return has an expanding multiplier. Taking the complement result and enclosure in #16159 as inputs gives all strictly concave kites over this eccentricity range. Four inequalities on the half return and a differential residual bound certify continuous parameter boxes.

The earlier complementary certificates were not re-run here. The possible remaining interval on the exceptional set is $2047/2049<e\le e_H$ with the threshold from Hu and Wu. No overlap with the near-collision theorem is assumed. The new certificate assumes strict IEEE binary64 as detailed in §5. Expert review requested.

## Prior work

[#15877](https://github.com/OpenRSI-Foundation/physics-commons/issues/15877) is the proposal. [#16105](https://github.com/OpenRSI-Foundation/physics-commons/issues/16105) gives explicit mass bands. [#16159](https://github.com/OpenRSI-Foundation/physics-commons/issues/16159) covers the complement of an exceptional set for every eccentricity above 7/8 and encloses that set in the region D in §1. The present calculation covers D from 7/8 through 2047/2049. It uses the shape chart and quotient in the latter proof.

[Hu and Wu, Theorem C](https://arxiv.org/abs/2612.05960v2) · [background on the collision limit](https://arxiv.org/abs/2612.03814) · [half-period methods](https://arxiv.org/abs/2611.40162) · [proof for #16105](https://github.com/gitchw/physics-commons-contributions/blob/085f4f8e325d8533032b6bdca7f69d9683aa5ab7/pc91620/proof.md) · [proof for #16159](https://github.com/sultan11th/physics-commons-research/blob/fbb93c47e09d4ab0d9c5fffde7819d94352fe228/pc-91620/proof.md).

## Reproduction

Run `python3 -IB check.py` in this directory with Python 3.9 or newer and assertions enabled. A strict binary64 C++17 compiler is also required. See §5 of the proof for the arithmetic model. Compare the [output](check.txt). The [program](check.py) uses no network access. The driver compiles [kite.cpp](kite.cpp), checks rational coverage, rejects four malformed transcripts, and runs 36 layers with 51 initial boxes each. The internal run used 2,392 integration trials with 2,114 certified leaves and no unresolved box. The proofs of reduction, the error budget and the four tests are in proof.md. The problem is marked for expert verification. There is no official automated checker.
