# A current-moment envelope and a microscopic midpoint inequality

Denis Titov (Independent researcher) · [PC-2503](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2503) · [Revision of submission 848](https://github.com/OpenRSI-Foundation/physics-commons/issues/848) · Partial result

## What is established

* [General statement and its two limitations](proof.md). An equilibrium moment construction supplies an exact lower envelope for the Green–Kubo transform. Its explicit interpolation time is arbitrary. The entire hierarchy contains the spectral information needed to determine the DC coefficient.
* [A local disordered metal](metal.md). At half filling the charge channel of a block Anderson chain, with infinitely many orbitals taken first, satisfies $D\ge b V^2/\pi$ for every $b>0$. Here $b=\hbar/(k_B T)$ and $V^2$ is one equilibrium midpoint current covariance divided by the static variance. The coefficient is sharp at low temperature.
* [Control of the original velocity](cuts.md). A finite-moment bound holds in this chain. To find the exact low-temperature fraction captured by the spectral envelope, the proof treats fixed and escaping moment orders separately.
* [Several orbital groups and heat transport](channels.md). At fixed temperature, dilution among $N+1$ coupled groups gives order $1/(N+1)$ for both heat transport and the squared velocity. Detuning the hopping orbitals by $\pm\Delta$ gives order $\Delta^{-4}$ for both charge transport and the squared velocity. The comparison uses independent equilibrium and DC integrals.
* [Earlier spectral examples](scales.md). These illustrate the general theorem and its interpolation freedom.

All microscopic results are for the specified order of limits of disorder-averaged **quadratic** systems. The DC quantity is a susceptibility-normalized response. A single diffusive pole for the full thermal distribution is not assumed in computing it. A universal physical velocity for interacting systems, in particular at large Hubbard repulsion or with anharmonic optical and acoustic phonons, remains open. Independent mathematical and priority review is requested.

## Reproduction

Run from a clean copy of this folder. The first three commands need only the Python 3.9+ standard library. The last command also needs NumPy (tested with 2.3.5). Compare the numerical diagnostics to the displayed precision allowing roundoff.

~~~
python3 -IB replay.py
python3 -IB checks.py
python3 -IB scales.py
python3 -IB metal_check.py
~~~

See [spectral output](checks-output.txt), [scale output](scales-output.txt) and [microscopic diagnostics](metal_check.txt). The last script checks the recurrence identities in rational arithmetic, performs quadrature and finite-resolution comparisons and tests the independent density-pole expansion. It does not take an infinite limit by computation.

In a Mathlib project use the two source files or adjust the paths.

~~~
lake env lean Chain.lean
lake env lean Metal.lean
~~~

The [first report](lean-report.json) and [second report](metal-lean.json) identify the toolchain, source hashes and checks of eight and six auxiliary lemmas. No whole proof is claimed to have been formalized. There is no official checker listed for this card.

The [work log](log.md) describes the [original technical selection](trace.jsonl) and [revision selection](revision.jsonl). The replay checks the original version's hashes and reconstructs the revised files from the two records without running the embedded commands.
