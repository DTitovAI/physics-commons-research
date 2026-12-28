# PC-91162 · Convexity of the limiting reflector delay and explicit finite-facet bounds uniform in receiver width

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091162/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Correction to §10.** The point value imported from the proposal and the lower bound based on it are withdrawn. For every $\lambda>0$, the limit $F(\lambda)$ exists with computable two-sided enclosures. For integers $k\ge100$, $\Lambda\ge1$ and $N\ge10^9\Lambda^3 k^5$, the finite optimum satisfies
$$
 \sup_{0\le\lambda\le\Lambda-1}|J_N(\lambda/N)-F(\lambda)|\le101/k .
$$
This yields an $O_\Lambda(N^{-1/5})$ error on bounded intervals. The proof controls integer rounding by bounding both the number of active patterns and the total length in one pattern. Rescaling by inverse width gives a common program with variable count constraint and proves convexity of $F$. Define $F(0)=\lim_N J_N(0)$. The corrected §10 uses viewing ranges on each time prefix to prove $F(0)=\int_0^{\log 2}d(t)^2\,d[e^{-S(t)}(e^t-1)]\simeq0.19241309$ and $e^{-\lambda/2}F(0)\le F(\lambda)\le F(0)$. Hence the profile extends continuously to zero and is globally Lipschitz with constant $F(0)/2$. Strict decrease and the uniform $O(N^{-1/8})$ estimate on $0\le b\le1/4$ use the separate positive-width estimates from the end of §7 and §§8–13 of Zhang and Cui.

## Comparison

[Zhang and Cui, proposal 10408](https://github.com/OpenRSI-Foundation/physics-commons/issues/10408) supplies the optical coordinates, ordering observation and positive-width bounds above the geometric envelope. [Qingyun Qian, submission 10724](https://github.com/OpenRSI-Foundation/physics-commons/issues/10724) already gives convergence and a computable continuous nonincreasing profile by finite linear programs. My initial construction of the limit also mixes viewing-angle patterns. I found that earlier submission before posting and claim no priority for the existence result or that shared idea. The contributions beyond that work are in Sections 8–10. I bound the facet count needed for a given error and prove convexity by converting receiver width into a linear count budget.

The full-solution designation concerns the scope of the proof. The earlier submission covers the original question too. The thresholds are conservative, the programs can be extremely large, and no optimal rate is claimed. Section 10 explicitly identifies its inputs from Zhang and Cui.

## Sources

[Zhang and Cui, A narrow receiver and the cost of mirror blocking, §§3–13](https://github.com/DelicateNorman/segmented-reflector-delay/blob/742fae283bc531d1ea87f4259255319f995fd213/proof.md) · [Qian, A computable critical-width limit for segmented reflectors](https://github.com/QingyunQian/OpenProblemHunter/blob/b012c94bc280fdfd29bbd4004260cc477346e12a/problems/PC-091162-solution/proof.md)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script checks rational inequalities for both the asymptotic and finite proofs, vertex enumeration and a variable-budget toy example. The second uses physical parabolas with a counterexample to dropping drift. Neither evaluates a full precision mesh.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.


Run `python3 -I -B revision.py` from this directory for the additional [numerical checks](revision.txt). These internal diagnostics use the Python standard library.

Run `python3 -I -B finite.py` for [rational bounds](finite.txt) on the corrected endpoint, the former value and a second, grouped layout with 256 facets. The paired layout in revision.py uses a different partition. Neither finite construction is claimed to be optimal.
