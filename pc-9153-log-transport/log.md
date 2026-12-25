# Work log, 25 December 2026 UTC

1. Compared [Cotar and Petrache, (1.10)](https://arxiv.org/pdf/1707.07664#page=5) with the question and checked the pair convention in [Lauritsen, Theorem 2.1](https://arxiv.org/pdf/2103.07975#page=3). The uniform constant alone does not control rough nonuniform marginals. Reused Gaussian splitting from [#4419](https://github.com/OpenRSI-Foundation/physics-commons/issues/4419) and padded periods from [#4422](https://github.com/OpenRSI-Foundation/physics-commons/issues/4422).
2. Localized a nonnegative variance rather than two separately divergent integrals. Estimated the high-density tail at each Gaussian parameter by splitting the smoothed density at $t^{1/4}$ and the initial density at $t^{1/8}$. This reduces the necessary integrability to finite positive entropy and the log moment. Checked the regular self term with nearly square triangular periods.
3. Constructed an exact common marginal by a keep-or-replace kernel and random permutation of independent blocks. Rounding each square alone would leave fractional masses. Combined them at increasing diameters and treated the last integer globally. Tested both limiting counts at integer cell mass in the proof.
4. Reproduction from this directory with Python 3.9 or later

       python3 -I -B check.py

   The heat integral and the independent Epstein derivative evaluation both give about $-1.3211174284$. Six dilations distinguish the sign and factor. Nine Gaussian checks, 143 exact probability tests and eight mass ledgers pass. [Recorded output](checks.txt) and [review](review.md) describe their scope.

[Technical selection](trace.jsonl) contains UTC source metadata, selected search parameters, proof and test edits, mathematical notes and internal runs. It is a partial record.
