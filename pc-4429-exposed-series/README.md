# Rational series for exposed non-Shannon rays

Denis Titov · Independent researcher · [PC-4429](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4429)

[Formula (1)](proof.md) specifies fifteen real coefficients by a single ordered series with finite rational summands. For each integer $k\ge256$ it gives a globally exposed ray of the four-variable dual. Its value on the exceptional Shannon vector is $-1$. Two independent size bounds separate infinitely many of the resulting rays. A variation over rational prices is complete together with the Shannon inequalities.

**Scope for review.** This is a proposed answer if an explicit convergent real series suffices for the written question. I submit conservatively as partial. I do not have a computable time at which a prescribed number of digits is guaranteed correct, or an integer solution to the registered theorem. Independently, §9 supplies finite rational test profiles and a logarithmic lower bound on the number of cuts for a prescribed error. This finite consequence does not depend on how explicit coefficients are interpreted.

## How to check

1. Read [the coordinate table](coordinates.md) and [the construction and proof](proof.md). The key steps are (5), stabilization under shrinking feasible sets, and (6), a strict tangent inequality. The last part of §5 treats **all** global decompositions, including summands that are nonnegative on the full Shannon cone.
2. With Python 3.12, standard library only, run `python3 -B check.py` and `python3 -B stress.py` in this directory. The first output is [here](checks.txt). The first four summands are checked including an example showing why truncation fails. `python3 -B series.py 4` evaluates them. The general enumeration grows very rapidly.
3. [Exposure.lean](Exposure.lean) contains auxiliary algebra and the implication from unique contact to extremality under explicit hypotheses. In a Lean 4.35.0 Mathlib environment run `lake env lean Exposure.lean`. See [report](lean-report.txt). The [official output](check_output.txt) is for the package from [OpenPhysics-Bench](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) run against the written directory. There is no `Solution.lean` for the integer task.

## References and relation to prior work

[Dougherty, Freiling and Zeger, §§IX and XIII](https://arxiv.org/abs/1104.3602) give the Matúš witness inequality in (80) and ask about inequalities that cannot be superseded. [Matúš and Csirmaz, §6](https://arxiv.org/abs/1310.5957) provide the geometric decomposition. [Csirmaz, §3](https://arxiv.org/abs/2612.21228) gives the binary examples. For comparison see [copy-string optimization](https://arxiv.org/abs/1310.4638), [the survey of inequality methods](https://arxiv.org/abs/2509.12439) and [Chang on the Ingleton score](https://arxiv.org/abs/2610.05168). Extremality relative to a finite search and improving the best score are different questions. My earlier [support-function argument for measurement simulation](https://github.com/OpenRSI-Foundation/physics-commons/issues/2346) suggested working with a dual price and constructing its contact point. No measurement theorem is needed.

[Development log](log.md) · [Selected technical record](trace.jsonl) · [Checksums](SHA256SUMS)
