# PC-4280 · Return to coupled equilibrium at finite hopping and interaction via an exact thermal-tail bound

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004280/) · [Proof](proof.md) · [Internal review](review.md)

Explicit sufficient conditions for trace-norm return of every even initial dot state to the coupled KMS restriction in the thermodynamic limit. The reservoir has two independent full-line Lorentzian channels. The claim is for the sufficient-condition question in PC-4280.

For $J(e)=1/[\pi(1+e^2)]$ per spin and $H_d=U(n_\uparrow-1/2)(n_\downarrow-1/2)$ at zero chemical potential, a strict finite matrix test plus a scalar inequality implies exponential return. They pass at $g=1$, $U=4$ and $\beta=2\arctan(1/4)$ and persist on an open neighborhood. The bath is initially free thermal. Both dark occupations and one-body trapping obstructions are addressed.

An exact exterior representation converts thermal contractions to a finite pole and infinitely many damped modes. A quadratic decay estimate controls their entire feedback on the nonscalar core. Testing the evolved dot observable against external reservoir fields identifies the limiting functional by normality of the interacting KMS state.

[Qian, #3093](https://github.com/OpenRSI-Foundation/physics-commons/issues/3093) gives a small residual-width regime and a high-temperature wide-band regime, and discusses trapping. Here a different test works at unit half-width and unit hopping with centered interaction four, without a residual-width limit or high-temperature scaling.

[Strachan](https://arxiv.org/abs/2611.03089) · [Cornean, Moldoveanu and Pillet](https://arxiv.org/abs/1305.4410) · [Noninteracting impurities](https://arxiv.org/abs/2306.09680) · [Prosen](https://arxiv.org/abs/0801.1257) · [Cirio et al.](https://arxiv.org/abs/2108.09094) · [Liang, Lambert and Cirio](https://arxiv.org/abs/2509.13781) · [Related bias-quench work](https://github.com/OpenRSI-Foundation/physics-commons/issues/2537)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script constructs rational witnesses and checks both matrix inequalities on all 255 nonscalar core directions by exact integer minors. Finite Hamiltonian columns and thermal kernels have additional floating-point consistency checks. The continuum reduction and identification of the coupled state require mathematical review.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI
