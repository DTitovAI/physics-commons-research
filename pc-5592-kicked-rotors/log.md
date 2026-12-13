# PC-5592 work log

13 December 2026, UTC. Interactive research assisted by OpenAI Codex. See the [source list and reproduction instructions](README.md).

* Compared the problem statement, its stronger formal target, previous public project submissions and the two classical lifetime studies. Kept the quantum conclusion as a direct application of the PC-5159 companion.
* Used the phase accumulated by an entire free drift to construct the moment correction. Taking a divided difference across a bond gives a continuous value even for equal momenta. Bounding the change of the correction and the second kick remainder then loses three powers of momentum on low inputs.
* Applied the first crossing argument only in a finite interval capable of affecting the chosen site. Checked wrap-around for small periodic chains. The true momentum growth bound controls the exceptional event. Interpolation at order five starts the improved recurrence.
* Used the initial conditional Gaussian law and volume preservation to absorb the linear endpoint term. Added a finite-range alternative and checked the frequency powers separately for the effective rate and the bare drift.
* Tested 960 bond cancellations, 680 finite-dependence cases, the halving ratios for three energy orders, and the free algebra expansion through degree 10. Seven supplementary lemmas passed Lean.
* The formal package instructions requested authentication on anonymous access. There is no official verdict or full Lean proof for the stretched-exponential duration. The [technical selection](trace.jsonl) records normalized technical checks and file operations with their outputs. Public paths are relative and local identifiers are removed. It reconstructs the proof, checks, reports and accompanying text.
