# PC-2837 · A reciprocal optical dimer that restores an exceptional point under independent loss and detuning offsets

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002837/) · [Proof](proof.md) · [Internal review](review.md)

Whole problem as a constructive question. We give sufficient device conditions, their stability and range under changes of the settings, and an identification test with an explicit obstruction. Both constructions require matched coherent drives. The results concern coupled-mode models, with no claim of fabrication or classification of all nonlinear materials.

A driven reciprocal pair with bounded material coordinates converges from all finite optical starts and interior material states to an exceptional point for every differential loss and detuning offset in an open rectangle, even with strictly dissipative optics. In a second model with material relaxation the branch has a Hurwitz linearization exactly for $k>\epsilon g$ at positive real $H$, with stability persisting nearby for complex $H$. Two calibrated optical probes with no direct material input identify mode coalescence separately from a nonlinear fold, while unrestricted instantaneous couplings allow identical field histories with different mode multiplicities.

Two optical beat quadratures cancel the mixed term in a decreasing energy for the field mismatch and the internal offset. A barrier at the material boundaries gives global convergence. Letting the common optical eigenvalue move gives the second response law. A simple leak instead splits the repeated eigenvalue at order $\sqrt{\eta}$ for fixed nonzero offset and small leak rate $\eta$.

[Qian, #3006](https://github.com/OpenRSI-Foundation/physics-commons/issues/3006) gave stable operating points at selected settings, discussed integral feedback and gave a signal–idler test for site-intensity laws. Here a bounded internal response achieves global restoration over a two-real-parameter range, a second law admits fixed-field relaxation, and auxiliary optical inputs test the frozen matrix under a different response hypothesis.

[Zhang et al.](https://arxiv.org/abs/2609.01239) · [Ramezanpour](https://arxiv.org/abs/2310.16259) · [Uemura et al.](https://arxiv.org/abs/2509.01062) · [McKenzie and Stamps](https://arxiv.org/abs/2612.19278)

## Reproduction

Run in this directory using Python 3 and the standard library only.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script checks 960 polynomial and stability cases, 729 Gaussian-integer cases and 48 common-pump versus auxiliary-probe cases. Six trajectories were integrated at two step sizes, including two leaking controls. These are finite diagnostics.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
