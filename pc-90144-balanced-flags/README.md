# PC-90144 · A neighborhood of complete depolarization for strong channel decompositions for prime-power outputs of dimension at least three

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090144/) · [Proof](proof.md) · [Internal review](review.md)

Strong Ruskai–Audenaert conjecture near the completely depolarizing channel. This includes a full-dimensional neighborhood of Choi rank nine for qutrits. Arbitrary channels remain open.

For input d ≥ 2 and prime-power output q ≥ 3, a whole neighborhood of I/q in the unnormalized Choi convention admits exactly q equal parts of Choi rank d. A sufficient radius is given by a finite-dimensional singular value in (1), explicit for output three. For d = q = 3 it suffices that ‖3J − I₉‖_F ≤ 1/40.

Correct the traceless partial traces continuously and equivariantly over a unitary orbit. The remaining scalar residual has a zero by a frame bundle obstruction, or just a circle lifting argument for three outputs.

[Proposal #1784](https://github.com/OpenRSI-Foundation/physics-commons/issues/1784) by Qian. The low-rank guarantees of [Qian #2022](https://github.com/OpenRSI-Foundation/physics-commons/issues/2022) and [Zhang and Cui #2084](https://github.com/OpenRSI-Foundation/physics-commons/issues/2084) reach rank five for qutrits. Kumar and Wolf proved nonempty interior and the weak qutrit result. At this specific center the full scalar derivative vanishes for every flag. The proof handles it by a separate symmetry argument.

[Ruskai, §2](https://arxiv.org/abs/0708.1902) · [Kumar and Wolf](https://arxiv.org/abs/2607.23066v1) · [Basu and Kundu](https://arxiv.org/abs/2103.02500v2) · [Qian, equal thirds](https://github.com/QingyunQian/OpenProblemHunter/tree/8356efa3d2f646242f5864d4688b5c4452a0182b/problems/commons-dec17/PC-90144) · [Zhang and Cui](https://github.com/DelicateNorman/pc-90144/blob/91b0b49d1d62d375994cf85915f4a12f95ff3082/proof.pdf) · [Example verifier](https://github.com/QingyunQian/OpenProblemHunter/blob/a45bf1447b1f8688c9db51ea4e966d96c4eb8f49/proposals/audenaert-ruskai-choi-rank/verify.py)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks include the radius constants and character products in seven sizes. The verifier attached to the proposal accepted four additional numerical qutrit examples and rejected four rank controls.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
