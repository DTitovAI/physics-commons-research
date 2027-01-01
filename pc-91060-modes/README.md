# PC-91060 · Conductivity contrast for neutral coatings around an insulating hole

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91060) · [Work log](log.md)

Yue Ma [#12497](https://github.com/OpenRSI-Foundation/physics-commons/issues/12497) proved the posted asymptotic. The additions are an upper error rate and a uniform comparison for arbitrary finite sets of orders with diverging reciprocal sum. Section 3 controls the phase across gaps. Sections 5–6 bound the local contrast from the excess cost. Section 7 corrects the finite layers to exact neutrality. The lower obstruction of Soga [#10130](https://github.com/OpenRSI-Foundation/physics-commons/issues/10130) leaves a rate gap.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The cost identities, virtual transfers and complementary averages are rational tests. Complex contour checks and a small projection test use floating point, so last digits may vary. The exact finite correction is proved analytically. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)
