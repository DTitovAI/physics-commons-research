# PC-1676 · A real-time criterion for an entropy clock to converge to modular flow

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

On a fixed observed algebra in a faithful cyclic separating representation, compact-uniform pointwise strong-star convergence to the calibrated modular flow is equivalent to scalar equicontinuity in the limit, asymptotic weak commutation with the commutant, and a Gaussian identity for the two orders of correlation. A closed qutrit-pair model with a readable internal reference has vanishing entropy rate but a nontrivial limiting motion, modular precisely for $p_1^2=p_0p_2$. Removing the diagonal interaction preserves both clock records and gives identity dynamics.

The theorem specifies its topology, clock coverage and fixed state. It uses two-sided monotone clock branches and real-time data. The model uses increasing coarse-graining volume and ensemble readout. No statement of convergence for a particular laboratory experiment is made.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. Numerical checks use a grid on the reference branch and integration of the Gaussian identity on three matrix units. They illustrate convergence and failure for two different states. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-1676 · Entropic time and algebraic thermal time](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1676) · [Barontini, Eq. (3)](https://doi.org/10.1103/1h9j-df4k) · [Connes and Rovelli](https://arxiv.org/abs/gr-qc/9406019) · [Earlier rotating-pair proof](https://github.com/QingyunQian/OpenProblemHunter/blob/28d65362a5619d03d900f4eb9770a1c540eae474/problems/PC-001676-result/proof.md)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
