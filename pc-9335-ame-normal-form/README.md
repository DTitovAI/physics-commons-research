# PC-9335 · Finite transverse coordinate slices and canonical representatives for all labelled AME(4,d) states

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009335/) · [Proof](proof.md) · [Internal review](review.md)

The canonical-representative branch for all labelled AME(4,d) tensors, d ≥ 3, including degenerate and symmetric examples. The parameter domain, identifications and unique representative are specified explicitly.

With $r=2d^4$ and $k=4d^2-3$, fix any $k$ real slots on a specified rational grid. Impose three flattening identities and one nonzero tangent minor. The union of these slices meets every orbit. There are at most $3^{4d^2}(d+1)^3 5^k$ distinct hits per orbit per slice. A finite substitution rule using univariate real roots gives all identifications. Ordering the resulting records gives a unique representative. At d=4 and 6 this leaves 451 and 2451 real slots respectively before the flattening constraints.

Every pair marginal is scalar, giving an isometric local orbit derivative once redundant phases are removed. A largest minor and quantitative local inversion yield a universal grid. A diagonal deformation handles extra singular components of the substitution equations.

[Qingyun Qian #2924](https://github.com/OpenRSI-Foundation/physics-commons/issues/2924) gives explicit identifications for an order-four affine phase family and effective general existence bounds. We take the alternative route of canonical representatives for the entire locus. The order-four example is standard. The real order-six example is due to Pandya.

[Goyeneche et al.](https://arxiv.org/abs/1506.08857) · [Rather et al.](https://arxiv.org/abs/2212.06737) · [Pandya, Table I](https://arxiv.org/abs/2610.16673v2) · [Previous proof](https://github.com/QingyunQian/OpenProblemHunter/blob/ea141bcb51dedb8df181a61edbc93f0f24226bc8/problems/PC-009335-ame-orbits/proof.md)

## Reproduction

Run in this directory using Python 3 and the standard library only (Python 3.9 or later).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact checks on 16-term and 60-term examples give ranks 61 and 141 on zero coordinates, with duplicate-column and missing-entry controls.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
