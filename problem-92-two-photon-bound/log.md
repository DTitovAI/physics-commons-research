# Development and checks

16 December 2026 UTC

* 05:16–05:31. Checked task inputs and conventions. For prior achievable performance consulted the bibliographic records of [Pittman, Jacobs and Franson](https://arxiv.org/abs/quant-ph/0107091) and [Zeuner et al.](https://arxiv.org/abs/1708.06778). Began with two data superpositions vanishing at the same clicked detector. The surviving quadratic has rank at most three, giving a necessary sparsity condition.
* 05:32–05:38. Split records by the two response ranks. A separate estimate for each record would charge the same ancilla repeatedly. Instead sum the squared creation amplitudes over all detector occupations and use annihilation in the original data columns. Leakage permitted the mixed-rank case to be charged to one retained component. This gave Theorem A.
* 05:42. Generated the eight-mode control locally. The original checker gave exactly one quarter from four records. It used its built-in frozen comparison, as stated in its output.
* 05:43–05:49. Extended the budget to one direction of crossing and a dark input on the crossing side. The tentative argument for a single active B label assumed orthogonality across different records. This was unjustified. Section 5 instead allows two labels and proves their squared dark transmissions are at most one half. The reversed detector ranks and general crossing still obstruct this proof.
* 05:50–05:55. Multiplication tests found an incorrect projected norm in the one-way example and a nonzero same-block term in the first mixed-rank example. Corrected both, including the crossing amplitude and ancillary polynomial. All four logical inputs pass in the replacement. Added a mixed-state corollary by positivity of the channel decomposition.
* 05:54–05:55. The rerun of the official checker took 0.025 seconds wall time. Adding the invalid double click in row 4 was rejected for leakage. The separate exact Python checks took 0.395 seconds. The complex tests covered 58 cases below and 42 at or above the half threshold.

Run python3 -IB verify.py and python3 -IB sectors.py here. The separate official command is python3 -IB /path/to/check.py submission. No original task file is redistributed.

The source cutoff is 2026-11-27. Public project status, including later notices, was consulted for comparison. No later research result enters the proof and no external implementation, circuit certificate or proof file was used. The status comparison is not a priority claim. The paper and tests require independent review.

[trace.jsonl](trace.jsonl) selects technical events including input references, working mathematical statements, file edits, failed examples and successful tests. File modification times are indicated for saved artifacts. Some outputs are excerpted and local paths are marked where removed. The record does not represent a complete session export.
