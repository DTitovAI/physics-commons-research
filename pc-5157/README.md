# Local Floquet–Magnus accuracy for a driven Markovian lattice

Denis Titov (DTitovAI), 6 December 2026. AI-assisted partial result for [PC-5157](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5157).

For finite-range drives on polynomial-growth lattices with uniform local bound $J$, the [proof](proof.md) constructs a time-independent superoperator with exponentially decaying connected interactions. Put $h=JT$, $\tau=Jt$ and let $d$ be the ball-growth exponent. Up to a fixed-support prefactor, the error on observables is bounded by $q/(1-q)$ for $q=C e^{-\gamma/h}\tau(1+\tau)^d<1$. This gives an exponential time window in inverse period, uniform in the volume. A local periodic correction treats intermediate times.

The effective superoperator need not generate a positive evolution. The two key steps are a local interpolation realizing the truncated period by a small perturbation of the actual drive, and a tree estimate on the entire Duhamel expansion using only the exact channel's contractivity. Section 6 gives a sufficient commuting-noise condition for Lindblad form, plus a generally CPTP approximation on a shorter window. No optimal timescale or arbitrarily growing graphs are claimed.

## Reproduction

Read [Sections 2–4](proof.md) for the analytic argument. The [project registry](https://github.com/OpenRSI-Foundation/physics-commons/blob/9b8e7916a0bd948f2161d3619fdbabe1e604e94e/problems/index.json#L30212-L30223) lists expert review, without an official checker. Run `python3 -I check.py` from this directory with NumPy, SciPy and SymPy and compare with [results.json](results.json). Small floating-point variations are normal.

The exact example takes two classical jump generators on three levels, first $1\to2$ then $0\to1$ on successive half periods. The diagonal restriction is realized by standard incoherent Lindblad jumps. In column convention the forbidden $0\to2$ entry of the logarithm has coefficient $-1/8$ at second order. Thus already the second-order generator would send zero population at level 2 negative immediately from level 0. The check also verifies cancellation of degrees 0 through 6 in (4) with exact rational arithmetic for degree-seven truncation. The second diagnostic uses a two-spin drive with interactions, transverse fields and dephasing. It compares direct evolution to cubic truncation at fixed total time and inside the next cycle, and checks the differential identities by a matrix exponential Fréchet derivative. These are finite examples, outside the need for the conservative small-period constants. They do not certify a theorem about unbounded volumes.

## Research context

- [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797) develop the closed-system transient Floquet–Magnus setting. [Mori](https://arxiv.org/abs/2203.16358) reviews open Floquet systems.
- [Schnell, Eckardt and Denisov](https://arxiv.org/abs/1809.11121), [Schnell, Denisov and Eckardt](https://arxiv.org/abs/2107.10054) and [Mizuta, Takasan and Kawakami](https://arxiv.org/abs/2008.13104) motivate the need to handle loss of Lindblad form. [Keliri and Schirò](https://arxiv.org/abs/2606.09727) study an enlarged Sambe space. Our bound acts on observables of the original lattice.
- [Barthel and Kliesch](https://arxiv.org/abs/1111.4210) study Markovian quasi-locality, [Bru and de Siqueira Pedra](https://arxiv.org/abs/1702.08869) use trees for Hamiltonian multicommutators, and [Cubitt et al.](https://arxiv.org/abs/1303.4744) study stability under mixing assumptions. Here the perturbing terms need only annihilate the trace and have a small weighted local norm. We derive the finite-time signed estimate explicitly, without assuming rapid mixing.

[Research log](log.md) · [Redacted execution record](trajectory.jsonl). Text and data CC BY 4.0, original code Apache-2.0.
