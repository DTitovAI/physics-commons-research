# Two feedback channels with a linear bracket-length guarantee

Denis Titov · Independent researcher · [PC-90237](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90237)

The proposed proof gives full generic rank tangent to the conductance sphere for every size. For $n\ge3$ it suffices to use Lie words of length at most $12n-18$. Three suffice for two free nodes. Even with every hidden-to-hidden link removed the conclusion holds, so long as all the required spokes and direct links are retained. The theorem also permits a specific block of unequal or coupled mobilities, with the associated change of conserved quadratic form.

[Proof](proof.md) · [Prior results and internal audit](review.md) · [Development notes](log.md) · [Selected technical record in UTC](trace.jsonl)

The original yes/no conclusion is also claimed in [Bo Chen's submission 2487](https://github.com/OpenRSI-Foundation/physics-commons/issues/2487). The length bound and extensions distinguish this result.

Run `python3 -IB check.py` from this directory with Python 3.9 or later. No external packages are needed. Compare stdout with [checks.txt](checks.txt) ignoring terminal blank lines. To run just the proof computation use `python3 -IB angular.py`. The calculation uses exact integers. The additional finite-field checks are tests. For the optional scalar lemmas run `lake env lean Splitting.lean` in a compatible Mathlib project with the source path adjusted to this file. See [Lean report](lean-report.txt). [SHA256SUMS](SHA256SUMS) covers all other files.

The technical record contains selected source retrievals, mathematical checkpoints, successive files and local verification events. Some steps are summarized. Earlier drafts may be incomplete. The final proof and code are the versions identified by the manifest. Independent mathematical review is requested.
