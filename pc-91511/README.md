# PC-91511 · Ordinary cusps for a nonelliptical mirror

Denis Titov · proposed full solution

Yes. I obtain at least six ordinary cusps at the first reflection for everywhere positive curvature. One flat point still allows at least five at the first reflection. With two or more flat points, even of infinite order, the second reflection gives at least five. In each case the same order works throughout a nonempty open set of interior sources.

For the first reflection a double critical point of the polar radius of curvature can be unfolded while preserving four alternating signs. If the double point could never move, the mirror would be an ellipse. For multiple flat points I instead use a boundary limit of the source, a two-reflection inflection formula and two separate grazing limits.

The proof counts only simple inflections in line space. It permits virtual branches, points at infinity and mirrors agreeing with a conic on a subarc.

[Proposal #14684](https://github.com/OpenRSI-Foundation/physics-commons/issues/14684) by Xiaotian Li asks [Conjecture 2 of Bor, Spivakovsky and Tabachnikov, p. 3](https://arxiv.org/pdf/2406.11074#page=3). The four-cusp lower bound leaves open whether extra cusps must occur. The circle result there and the [first-reflection theorem of Uskova](https://arxiv.org/pdf/2606.04132) for ellipses address the opposite class of mirrors.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3 with assertions enabled. The program checks local identities by exact rational arithmetic. The existence and persistence arguments are analytic and require reading the proof. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.
