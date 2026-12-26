# Technical work log · 26 December 2026 UTC

- Read [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11816) and [Grassl et al., §IV](https://arxiv.org/abs/1611.08962). The direct extension of the argument for primes 3 modulo 4 has an additional middle-degree term. An attempted low-degree recurrence used the wrong convolution indices and was discarded. No inference here uses it.
- Chose the place over 13 at which the third multiplier becomes a reflection in dimension 17. The all-unit case reduces to two levels. In the nonuniform case, direct elimination of the tall Fourier blocks found genuine rank failures.
- Tested a one-sided refinement. A preliminary experiment did not rephase the moved origin. After rephasing, one first-side line remains. Including the opposite test rules it out. The early failures in the selected records concern preliminary filters.
- Checked [the different composite-dimensional construction #3427](https://github.com/OpenRSI-Foundation/physics-commons/issues/3427). Compared the support strategy and recorded the scope difference.
- Repeated the calculation in standard Python with a separate field presentation, polynomial remainders and explicit original-matrix kernel calculations. The exploratory C++ implementation used direct elimination. Both final counts agree. A third calculation expanded cofactors of the exceptional block by hand-coded determinant recursion and evaluated the two witness frequencies.
- Run **python3 -I -B check.py** for the complete final finite check. See [output](checks.txt) and [scope audit](review.md).

The UTC records in trace.jsonl include exploratory code, some of which was replaced. The final certificate is check.py together with proof.md.
