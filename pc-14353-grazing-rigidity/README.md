# PC-14353 · A single grazing collision rules out a geometric coboundary for every finite-horizon Sinai table

**Proposed full solution.** All finite-horizon tables in PC-14353. Both the pairwise distinction on $(0,t_*)$ and the comparison of the measure of maximal entropy with the smooth collision measure.

The stable log Jacobian cannot be cohomologous to a constant even with a measurable transfer finite almost everywhere for the smooth measure. A hypothetical transfer has bounded essential oscillation along homogeneous stable leaves. The two regular images obtained by leaving a near-tangent contact in opposite directions meet the leaves in lengths of order at most the strip mass. Integrability of inverse leaf length gives tightness on each image. Yet reversal and the area Jacobian force the sum of the two transfer readings to diverge. It follows that $P''(1)>0$. Analyticity excludes every affine subinterval, proving the two distinctions.

I found no earlier submission indexed to PC-14353. Baladi and Demers give the pressure criterion. Climenhaga, Demers, Lima and Zhang construct examples with periodic exponents tending to infinity. The argument here works directly with the smooth collision probability on each table.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014353/) · [Proof and sources](proof.md) · [Internal review](review.md).

No sparse recurrence condition is used. The finite checks test derivatives, the orientation and a fixed-hit construction. The universal conclusion depends on the proof, in particular the estimate on shrinking transverse strips.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
