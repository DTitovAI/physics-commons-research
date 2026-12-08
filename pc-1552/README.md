# PC-1552 · When a regular optical coupler beats all six exceptional points

In a two-pass, two-resonator optical model a regular setting with one photon in the lossy resonator delivers more phase information than any of the six exceptional settings, even when each of those is allowed to optimize over arbitrary one-photon probes entangled with an idle reference. This holds for every common collection efficiency $0<\eta\le1$. The regular lower bound is $0.511835\eta$ and the exceptional upper bound is $0.511826\eta$. The gap to the best exceptional point is small.

The example uses two fresh excited atoms, number-selective gain with cross-saturation, one vacuum loss port and two accessible emitted bins. No conditioning on a successful event is used. The pole calculation is for the repeated channel. The information calculation is for a finite two-pass experiment. No measurement of a laboratory device or assertion about arbitrary gain media is made.

## Reproduction

Read [the proof](proof.md). Run `python3 -I verify.py` in this folder with Python 3.9 or later, keeping [reference.py](reference.py) alongside [verify.py](verify.py). The deterministic certificate uses the standard library. Compare with [verification.txt](verification.txt). It isolates the discriminant roots, checks the double poles and their visibility, solves the output SLD equations for each localized launch, and proves bounds for arbitrary probes using Bernstein coefficients. The project specifies expert review for [this problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1552). These are author checks.

An optional second implementation, `python3 -I crosscheck.py`, uses NumPy. It builds the coupler from its generator, splits the field into three modes at once, and estimates phase derivatives numerically. It samples efficiencies and probes, including entangled inputs. See [sample output](crosscheck.txt), [work log](log.md) and [technical record](trace/README.md).

## Sources

- [Physics Commons PC-1552](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1552). Scope. The related [PC-377 submission and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/110), [fixed-port comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/110#issuecomment-7372911077) and [finite-memory submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/118) concern different settings.
- [Roadmap on structured waves, section 6](https://www.attoscience.ca/pdf/Bliokh_JOptics_2023.pdf) and [Exceptional Points in Photonics](https://arxiv.org/abs/2609.01239). Background on non-Hermitian optics and the need to include saturation and noise.
- [Quantum collision models, section 5.7](https://arxiv.org/pdf/2106.11974). Repeated atomic pumping. The number-selective pulse in the proof is specified here.
- [Quantum Noise Theory of Exceptional Point Sensors](https://arxiv.org/abs/1805.12001) and [Fundamental Limits of Non-Hermitian Sensing from Quantum Fisher Information](https://arxiv.org/abs/2603.10614). Linear amplification and scattering comparisons.
- [Noise-Induced Limits on Responsivity and SNR for Nonlinear Exceptional Point Sensing](https://arxiv.org/abs/2509.20346). Nonlinear fluctuation analysis. [Exceptional-point Sensing with Quantum Advantage](https://arxiv.org/abs/2611.22125) treats engineered reservoir noise.
- [Quantum estimation for quantum technology](https://arxiv.org/abs/0804.2981), [The elusive Heisenberg limit in quantum enhanced metrology](https://arxiv.org/abs/1201.3940) and [Metrology of open quantum systems from emitted radiation](https://arxiv.org/abs/2504.13815). SLD, channel extension and output-state estimation.

Denis Titov · Independent researcher · AI-assisted research using OpenAI Codex (GPT-6). The code is covered by the repository's [Apache 2.0 license](../LICENSE-APACHE-2.0.txt).
