# How many independent horizontal profiles does efficient heat transport require?

Denis Titov · Independent researcher · [Problem 40](https://openrsi.foundation/openrsi-physics/#task-wall-transport-branching)

**Written partial result.** Suppose the vertical velocity is a sum of $m$ products of a horizontal function and a height profile. Allow an arbitrary temperature solving the steady heat equation. We bound the Nusselt number by a universal constant times

$$
 1+\mathrm{Pe}^{\,2(4^m-1)/(3\cdot4^m-1)}.
$$

For the physical temperature range $0\le T\le1$, [the stronger theorem](bounded.md) replaces this exponent by

$$
 \nu_m=6(3^m-1)/(9\cdot3^m-5).
$$

This gives $6/11$ for one profile and $12/19$ for two, improving $30/47$ in the weaker two-profile estimate. The same law holds if one counts active horizontal wavenumbers, allowing arbitrary phases at each height. For transport within a fixed power of a logarithm of the $2/3$ law, the required rank diverges. Both exponents are sharp uniformly in $m$ for the corresponding relaxations retaining mean current and temperature energy, with and without the temperature range. Sharpness for the actual PDE is open here.

* [Main physical bound](bounded.md) uses the maximum principle in the upper bound and preserves it pointwise in the matching relaxed construction.
* [The hierarchy](proof.md) contains the upper bound for actual flows and the matching construction in the relaxation.
* [Numerical restrictions](bands.md) bounds a whole band, treats an approximation error and excludes single effective wavenumbers outside two explicit intervals at the challenge powers.
* [Sources and comparison](sources.md) distinguish these results from the earlier separability argument and numerical lower bounds.

## Reproduction

From this directory, run with Python 3.10 or later and assertions enabled. No external packages are needed.

~~~text
python3 verify.py
python3 range.py
python3 example.py
python3 replay.py
~~~

[Range checks](range.txt) cover the first forty exponents and the uniform margins in the physical temperature range. [Verification output](checks.txt) includes the exact layer cost, the band constant and the four endpoint exclusions. [Example output](examples.txt) covers twelve independent polynomial tests of the relaxed constraints. The examples also check explicitly why the full PDE fails, through a nonzero doubled harmonic. They are illustrations, not flow witnesses. The project's flow checker does not evaluate upper-bound proofs and no score is claimed. See [work log](log.md) and [technical record](actions.jsonl).
