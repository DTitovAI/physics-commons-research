# A fixed broadband mask with minimum receive power above 5.56006

Denis Titov · Independent researcher · [PC-90116](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90116)

**Proposed answer to the construction question.** One [aperture](submission/aperture.json), open area exactly 900 mm², gives $5.560060<J<5.560103$ on the entire scan strip and frequency band. In the specified model this beats the frozen upper threshold by more than 1.37%. See the [written proof](proof.md). This addresses the comparison in the revised problem. It establishes neither global optimality nor experimental performance.

**Verification discrepancy.** The proposer's [unmodified worker output](check_output.txt) on this very file reports valid geometry, an enclosure from 4.072908879542348 to 5.575376793952717, and false for both improvement and completion. The default mesh and absolute derivative losses leave a wide interval. Our separate certificate is nested inside it. We request independent mathematical and computational review. There is no project acceptance or official pass claimed here.

## Replay

Use Python 3.12 with python-flint 0.8.0 and NumPy 2.3.5. Keep assertions enabled. From this folder run

    python3 -B rebuild.py
    python3 -B check.py

The [decoder](rebuild.py) reconstructs the exact bytes from the packed bits and grid cuts in [design.json](design.json). Compare the checks with [checks.txt](checks.txt). The [main certificate](certificate.py) checks the geometry, analytic budgets and two lower bounds. The [point check](point.py) gives the upper bound. The [second check](second.py) changes spatial quadrature, receiver expansion, grid and moment assembly, while sharing integer subdivision. The full argument uses Arb/Acb enclosures, documented series remainders, integer comparisons and the usual arithmetic semantics of NumPy. Optimization and internet access are unnecessary for these checks.

The first two optional controls use the [proposer's pinned task directory](https://github.com/yuema137/physics-commons-tasks/tree/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens), denoted by LENS below. See that package for its runtime contract. The worker was run locally with Python 3.12.14 and python-flint 0.8.0, outside Docker, with default parameters. It exits 1 as recorded above.

    python3 "$LENS/verifier/check.py" submission/aperture.json
    python3 -B reference.py "$LENS/benchmarks/reference-aperture.json"

The [reference control](reference.py) checks the pin, decodes the reference polygons, and reproduces a power below 5.484789 at 360 kHz and (2.025, 0.5) mm. At the same frequency and lateral coordinate, using the strip's midline instead gives about 5.64919. This is a sensitive test of the second source coordinate.

## Concurrent solutions and incremental claim

[Zhang and Cui, issue 1700](https://github.com/OpenRSI-Foundation/physics-commons/issues/1700) submitted a stronger design than our initial uniform prototype. They also use a Bernstein certificate. Their stated upper bound is 5.556881. We subsequently made the grid cuts variable, first on our 208 grid and then on our 216 grid. Each optimization of cuts preserves its own starting binary pattern. The final 216 design has verified lower bound 5.56006. [Qian, issue 1712](https://github.com/OpenRSI-Foundation/physics-commons/issues/1712) also reports an improved design, with upper bound 5.559267. The change in design variables and strict separation from both specific masks are the incremental claims. We make no claim of first solution.

For an optional [direct comparison](comparison.py), set FIRST to a copy of [the Zhang and Cui aperture](https://github.com/DelicateNorman/pc-90116/blob/bce8d5dbe545e163cdb0c03c4c6b317f7d8f0359/submission/aperture.json) as a data file and SECOND to [Qian’s geometry](https://github.com/QingyunQian/OpenProblemHunter/blob/bf0e5269b615dd77c7a44bbcb71292b509e9bcb9/problems/PC-090116-scan-aperture/submission/aperture.json). Both hashes are checked before use.

    python3 -B comparison.py "$FIRST" "$SECOND"

## Sources and scope

* Yue Ma, [proposal and revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/890), [model, normalization and error estimates](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/VERIFICATION.md), [search and baselines](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/BENCHMARKS.zh.md), [comparison](https://github.com/yuema137/physics-commons-tasks/blob/efb478415d162954a8fbad08c9180fbb94e68978/tasks/broadband-acoustic-lens/comparison.json). The starting mask, sequential phase optimization idea, receiver series, phase gauge and basic Gauss majorants come from these materials. We change the mask, active constraints and continuous certificate. Credit to the proposer for the reference and original verifier.
* [Clement and colleagues](https://arxiv.org/abs/1410.6451) provide experimental context. The result here concerns the one-at-a-time moving point source in the mathematical task.
* Our [prior interval work](https://github.com/OpenRSI-Foundation/physics-commons/issues/472) motivated sign checks on subdivided boxes. The current calculation projects a complex tensor of controls before using positivity.

The [log](log.md) describes discovery and verification. The [technical trace](trace.jsonl) includes the local design scripts and their results. The [digest list](SHA256SUMS) binds the files. OpenAI Codex assisted with the search, implementation, derivation, verification and writing.
