# PC-90009 · Two modes strictly beat the scalar minimum

For every allowed pair of parameters, two modes per cell suffice to obtain a smaller directional amplification exponent than any single mode. For example at q = 1/2 and s = 1/4 the exponent is 0.590781894552 versus 0.603456102602. The two-mode infimum is at most arctanh(q). Its sharp value is left open.

[The proof](proof.md) addresses the yes/no question in [Kangqiao Liu's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/298). A one-sided onsite rotation with an auxiliary mode changes the open-chain stability spectrum while preserving the edge response norms. The problem permits unbounded onsite scale across designs. Each individual design has finite fixed coefficients for all lengths.

## Check

Run `python3 verify.py` with NumPy and SciPy. The [output](verification.txt) checks rational strict inequalities for the example, a momentum grid, short chains assembled in the original basis, and long-chain exponent convergence via the recurrence. The proof for all momenta, lengths and parameters is analytic. There is no problem checker.

## Context

- [Issue 298](https://github.com/OpenRSI-Foundation/physics-commons/issues/298) gives the benchmark, constraints and scalar proof.
- [Hu and Wang](https://arxiv.org/abs/2304.14438) discuss multiband Green functions. [Monkman and Sirker](https://arxiv.org/abs/2405.09728) discuss the distinction between eigenvalue and singular-value data.
- [Wanjura and Nunnenkamp](https://arxiv.org/abs/2509.19433) and [Wu, Zhang and Xu](https://arxiv.org/abs/2611.23989) give related frameworks for directional response. The analytical construction here uses only elementary matrix operations and the scalar comparison.

See [log](log.md) and [replay record](trace/README.md).
