# PC-5257 · Which stationary Kerr bulks admit a robustly stable edge? An opposite-sign frequency criterion

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005257/) · [Proof](proof.md) · [Internal review](review.md)

The full prediction and boundary-data question in a specified class. We treat small excitations of two-dimensional periodic Hamiltonian photonic profiles with separated bulk metric signs. The half-space profile can relax at the cut and lack edge periodicity. Termination design allows ordinary and phase-sensitive finite-range strip couplers and coherent sources.

Let $S$ be the positive-metric block spectrum and $c(E)$ its below-cut Chern number. A strongly stable termination exists exactly when $c(E)=0$ at every $E\in -S$, including frequencies covered by a topologically trivial opposite-sign band. For an actual edge with doubled generator $L_e=JH_e$, strong stability is equivalent to $Jp(L_e)\ge\eta I$ for some real odd polynomial and $\eta>0$, and the protected signed flows follow from the two bulk blocks.

Separated signs give a canonical Hermitian reduction. Zero-Chern clusters can be lifted together and compressed within their interval bounds. A contact of signs in bounded dynamics admits arbitrarily small finite-site destabilizers. A source held fixed through cutting gives a relaxed Kerr example with an additional nonlinear stability bound.

[#3069](https://github.com/OpenRSI-Foundation/physics-commons/issues/3069) treats semidefinite Hessians including a free phase mode and discusses extra data for indefinite boundaries. Here we allow an indefinite bulk, exclude free phase modes and decide existence of a strongly stable termination with the bulk held fixed. Related stationary-wave questions use Kerr models in [#3097](https://github.com/OpenRSI-Foundation/physics-commons/issues/3097) and [#3781](https://github.com/OpenRSI-Foundation/physics-commons/issues/3781).

[Jalali Mehrabad et al.](https://arxiv.org/abs/2305.16528) · [Sone et al.](https://arxiv.org/abs/2307.16827) · [Chaudhary, Levin and Clerk](https://arxiv.org/abs/2104.07449) · [Peano and Schulz-Baldes](https://arxiv.org/abs/1708.08798) · [Peano et al.](https://arxiv.org/abs/1604.04179) · [Graf and Porta](https://arxiv.org/abs/1207.5989) · [Zhou and Wan](https://arxiv.org/abs/2410.19539)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script tests two Chern meshes, two relaxed finite ribbons and three resonant perturbations. The half-plane conclusions use the proof.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
