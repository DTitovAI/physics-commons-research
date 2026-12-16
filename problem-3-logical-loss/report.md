# Reproduction report

16 December 2026 UTC. Python 3.12 and C++17 on one machine, serial search. No cluster, solver service, external logical words or distance certificate. The main search runs in a single process and uses the original two check polynomials. All verification commands below are relative to this release, except that the original checker must be provided separately by an authorized user.

| Command | Measured wall time in seconds | Main observation |
|---|---:|---|
| python3.12 -IB verify.py --full | 60.861 and 60.939 | 275,059 roots, 273,259,568 last-layer tests, 15,796,822 closed records before rotation counts |
| python3.12 -IB verify.py | 11.240 on the final rerun | 7,701 roots, same logical orbits and histogram |
| python3.12 -IB incidence.py | 1.410 | all 63 part-size rows reproduced, at most 8,607 live states |
| python3.12 -IB /path/to/check.py submission | 0.031 on the final rerun | L1, valid upper certificate, reported score field -24 |

The Python drivers include compilation and checks in their wall times. The two full searches alone took 51.5379 and 51.5292 seconds, respectively. The first quick table generator used during development took 11.338 seconds including compilation and postprocessing. The short pilot timings and excerpts retained in [trace.jsonl](trace.jsonl) include 0.475 seconds to build the prototype, 0.812 seconds to analyze its output, 0.423 seconds for intersections and 1.056 seconds for a multipartite pilot. No separate timer was kept for every edit or elementary algebra check.

The distance comparison is deliberately limited. The official signed gap reports zero certified lower endpoint minus 24. This is not a negative physical distance or an official validation of the enumeration. The original program, challenge inputs and environment are available through the [benchmark provider](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/ctl-bb360-v2). The scientific computation is standalone.
