# PC-1179 · Species packing conditional on input use

**Partial result** by Denis Titov, assisted by OpenAI Codex. [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1179) · [earlier work](https://github.com/OpenRSI-Foundation/physics-commons/issues/10611) · [proof](proof.md) · [sources](sources.md) · [internal review](review.md).

At a non-invadable equilibrium in the question's sparse two-group model, conditional on at least one user of the supplied resource, (2)–(3) give the limiting number of survivors **per resource** under (1) and at both endpoints. This includes all fixed exchange fractions between zero and one half at leakage up to 0.81. The other branch, where the input has no user, remains present in the original sampling law.

For the example with $S/M\to200$, $\mu=0.01$, leakage $1/2$, $\kappa=\omega=1$ and iid uniform maintenance on $[1/16,1/8]$, the occupied-branch limit crosses one half exactly once between 8.5% and 9% cross-group exchange. These fractions refer to routing of leaked products. Dynamics must reach an equilibrium for the time-asymptotic application. Uniqueness or selection at arbitrary leakage and interior exchange is open beyond the sufficient condition.

The calculation uses an optimization with frozen supplies, a uniform local iteration bound, the probability that a constraint binds after being restored, and an inequality in logarithmic coordinates. No prescribed component size or lower cutoff on positive marks is assumed.

Run in this folder with Python 3 and assertions enabled. Only the standard library is needed.

```sh
python3 -I -B check.py
python3 -I -B stress.py
```

Compare with [checks.txt](checks.txt) and [stress_output.txt](stress_output.txt). The first checks numerical inequalities by exact rationals. The second exercises finite examples with floating point arithmetic. The argument for the large-system limit is analytical. There is no official checking program for this problem.

[Work log](log.md) · [selected technical history](trace.jsonl). The technical record is partial. It includes intermediate drafts, search and comparison metadata, calculations, tests and outputs, with personal details excluded. Use the final proof for all statements.
