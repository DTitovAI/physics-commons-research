# PC-12147 · One algebraically stable surface for the geometric generic complex billiard at every iterate

**Proposed full solution.** A single smooth projective birational model with functorial pushforward on every numerical divisor class for every positive iterate and degree at least three.

Blow up the $2d^2$ points of Weinreich's model. At any finite depth, a determinant in the finite free algebra of residual roots detects a critical endpoint over a marked axial tangency. A single specialization over a valued field makes every such determinant nonzero. Irreducibility of the marking and a dimension argument then exclude every finite return at the geometric generic point. Testing one further step rules out a simple point whose outgoing line contains a tangency elsewhere. The resulting surface is algebraically stable.

I found no previous submission indexed to PC-12147. Weinreich proposed the model and identified the possible critical returns. The related [PC-2305](https://openrsi.foundation/openrsi-physics/commons/p/PC-002305/) submission uses the same avoidance lemma for a growth question and adds the positive-characteristic case.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012147/) · [Proof and sources](proof.md) · [Internal review](review.md).

The paper supplies the model and contraction description. The proposed contribution is the all-depth exclusion on this model. The two billiard submissions share that argument, with no claim of independent discoveries.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
