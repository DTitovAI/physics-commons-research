# Work log · PC-91235

28 December 2026. Times are UTC. The final [proof](proof.md) supersedes the intermediate snapshots in [trace.jsonl](trace.jsonl).

- 11:39–11:44. Screened the catalogue, contribution index and public submission texts. Read the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091235/) and [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10980). Compared the oracle assumptions with the [OU sampling bound](https://arxiv.org/html/2507.11236v4) and the [larger class](https://arxiv.org/abs/2502.06200).
- 11:44–11:46. Tested a hidden word with a reward at the last level. An unrestricted reward jump risks a large covariance under a tilted observation. Introduced a reflected score walk so sibling averages differ by a controlled factor. A reference run stopped at half the eligible children controls adaptive search. Independent bit transitions could expose too many words, so used one active letter per block and a default child.
- 11:46–11:49. Wrote the tree method with depth m and branching 2^m. Integrated fast phases before comparing suffix averages. Used direct derivatives at short times. Checked all observation centers through periodic wrapping.
- 11:51–11:52. Finite tests included 49,152 and 9,216 reference simulations over two small tree shapes, 16,382 coupled paths and a cosine check of the posterior covariance identity.
- 11:52–11:54. The next comparison found [issue 12069](https://github.com/OpenRSI-Foundation/physics-commons/issues/12069). Read the [pinned article](https://github.com/polioyster-ux/PC-91235/blob/14c992891cab70afca6965f7312e865815f78d0f/Article.tex). Its theorem with arbitrary scale count already covers a strong lower bound in the larger-budget regime. Credited that sign and retained the tree construction as an alternative argument.
- 11:54–11:58. Developed Section 7 starting from the periodic product and doubling idea of that article. The individual Gaussian normalizers remove a factor of n in the width. The auxiliary gate fixes the minimum and a separate normalization fixes total mass. Rechecked the conditional auxiliary covariance in one direction, since a trace estimate would scale with all auxiliary coordinates. Verified the finite Fourier and mass examples.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

[Outputs](checks.txt) and [internal audit](review.md). The selected event file includes retrieval metadata, research notes, manuscript stages and check inputs and outputs. Some searches, attempts, commands, outputs and edits are omitted. Local paths and environment identifiers are excluded.
