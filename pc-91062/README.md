# PC-91062 · Maximum shear at the soft bulk corner by balanced moments, with an attainable 7/5

Denis Titov (DTitovAI) · proposed full solution, for expert review.

[PC-91062 · What is the sharp shear modulus at minimum bulk stiffness for an equal mixture of two finite elastic phases?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91062) · [Proposal #9414](https://github.com/OpenRSI-Foundation/physics-commons/issues/9414) · [Zhang and Cui, fixed proof](https://github.com/DelicateNorman/elastic-corner/blob/12de8caf7360aa2420027d231cb4bee00e56cc3a/proof.md) · [Ma, #12553](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553) · [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/fca62fd9ed2668cf533d9a4c3679d7a825b2d80f/results/pc-091062-elastic-axes/elastic-orthogonal.md) · [Milton](https://arxiv.org/abs/2008.03394v1) · [Bogdan, v3](https://arxiv.org/abs/2611.29402v3) · [Kern](https://arxiv.org/abs/2612.35862v1)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

The maximum at $K_*=24/17$ is given by the nested series (1) with the explicit rational table (6)–(9). Each outer upper bound $B_j$ is a series of nonnegative increments from $7/5$. They decrease to $M$. The table uses an exact polynomial rule for the expected cost of sorting a balanced sample, Fourier constant terms and moments of a ball. No unknown support values occur. Section 7 extracts equal-volume cells converging in all six responses.

Independently, $\displaystyle\frac75\le M<\frac{1493}{1064}-\frac{20}{361\cdot625^2}$. The lower construction mixes small rotations of three copies, with a quadratic loss at each step. The upper bound uses a soft-phase estimate of order $\beta^{3/2}$ for a mixed cubic term.

## Relation to prior work

Zhang and Cui gave $56925/40672\le M\le1493/1064-1/(2\cdot10^9)$ in the proposal. Ma raised the lower bound to $1.3999008064651205$ in [#12553](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553). I use the original cubic seed, mixed-minor identity and compatible shear trials. The small-step construction, sixth-moment improvement and series for the section are separate arguments.

The exact answer is an iterated real series. The finite bound $7/5$ is attained in the closure and is not asserted to equal $M$. There is no effective tail estimate for the continuum optimization. The finite table alone does not give two-sided numerical certificates to arbitrary precision. The small-rotation step applies also to cubic polycrystals in the companion PC-91524 argument. This claim concerns only the specified two phases and bulk endpoint.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3.10+ with the standard library. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The rational checks cover the seed, comparison constants, 32 mixed determinant tests, 45 reduced sorting tests against exhaustive enumeration and 11 interval and ball powers. They do not certify the continuum limits. The catalogue lists expert review and provides no automatic checker.
