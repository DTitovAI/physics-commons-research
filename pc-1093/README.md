# PC-1093 · Two propagating Bloch channels below the second homogeneous cutoff and a frozen-cut flux criterion

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1093) · [Proof](proof.md) · Proposed partial result

In a Dirichlet strip of width $\pi$, I construct a reciprocal scalar dielectric with $0<n\le2$ and at least two independent propagating modes per direction where the uniform index-2 guide has one. A relay with matched periodic leads transmits two unit singular values in each direction over arbitrarily many cells, using only extended modes of the actual guide. Under a stronger definition excluding positive closed-sector flux for coherent combinations at a frozen transverse cut, I prove the channel-count comparison and show why this example fails that stronger test.

The index layer has width $10^{-6}$ in the stated length units and $4-4 k_0^2=1/(6\cdot10^{18})$. This is a single-frequency construction with very small detuning. The proof bounds the infinite Fourier complement and certifies two simple crossings with opposite currents. It counts propagation in the actual periodic medium, without direct evanescent transfer between nearby source and detector planes. A closed transverse harmonic of a frozen slice can still carry net power in a coherent combination. I submit a partial result to make the port and near-field conventions explicit. I do not claim an interface to ordinary free-space pixels, a uniform-lead implementation, or bandwidth and fabrication guarantees. The [PC-429 discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/115) concerns multiple frequencies.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The program checks the bounds on the complementary modes, contour errors and endpoint signs. Run the optional [Fourier comparison](modes.py) with **python3 -I modes.py** and NumPy 2.3.5. This numerical test does not replace the infinite-dimensional argument. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Miller, Why optics needs thickness, including the supplement](https://arxiv.org/pdf/2209.03552) and [Roadmap on Nonlocality in Photonic Materials and Metamaterials, maximum number of modes conjecture](https://arxiv.org/html/2503.00519v1).
- [Borisov and Pankrashkin on periodic waveguide perturbations](https://arxiv.org/abs/1211.5786) and [their coupled-waveguide example](https://arxiv.org/abs/1203.0201).
- Nearby project discussions consulted for comparison include [115](https://github.com/OpenRSI-Foundation/physics-commons/issues/115), [129](https://github.com/OpenRSI-Foundation/physics-commons/issues/129) and [136](https://github.com/OpenRSI-Foundation/physics-commons/issues/136).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, verification and drafting. Python for rational checks and NumPy for a separate Fourier comparison.
