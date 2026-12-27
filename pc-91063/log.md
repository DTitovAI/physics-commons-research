# PC-91063 · Work log

27 December 2026 UTC. Selected technical notes and reproduced outputs accompany this log in [trace.jsonl](trace.jsonl).

## Target and prior result

The unrestricted equal-weight minimum in a window of 8/5 periods, specifically the open case N = 22. Real times, arbitrary phases, repeated visits and schedules with dependent tangent columns are allowed.

[Proposal #9425](https://github.com/OpenRSI-Foundation/physics-commons/issues/9425) by Xinglang Zhang and Zhiqing Cui gives 22 ≤ N* ≤ 28. I use their tangent tests and their prior exclusions below 22. I found no earlier solution by identifier in the checked catalogue, register or open and closed submission texts.

## Derivation and tests

I used the missing first and eleventh Fourier moments to reduce the dimension of the polynomial family. Floating root tracking suggested the subdivisions. A trial enclosure using the sum and sum of squares near the first collision was too wide for the lift test, so I replaced it with a real-root count. The final root and lift checks use only rational and integer operations.

The first search normalized integer times for the polygon test. In that normalization the factor is (1-zeta)/11 on the sum of integer lifts in elevenths. In the proof, times are in turns and the factor is 1-zeta. In the collision cell a Descartes count replaced the trial using the first two power sums. The span screen for optional extra turns was tightened, then all checks were repeated.

Reproduction commands used for the final pass are `python3 -I -B check.py` and `python3 -I -B crosscheck.py`. Both ran in the directory of the proof.

```text
Laguerre exclusions: 12
Parameter cells (real, chart 1, chart 2): 145 32 32
Cells using Descartes counts: 1
First-visit choices excluded: 4598
Second lift enumeration with decimal trigonometry and sorted tuples: 4598
```

The proof check covers 12 large-parameter exclusions, 145 + 32 + 32 cells and 4598 first-visit choices. A second routine rechecks the lift enumeration with decimal trigonometry and sorted tuples. This diagnostic is independent of the bit masks but uses the same root arcs.

## Decision

The exclusion of 22 is new relative to the cited note. The programs check a finite mathematical certificate. General feasibility at 23 through 27 remains undecided here. The submission is a partial result. The scope was checked against the expert-verification card and the pinned [sources](README.md). Verification here is internal.
