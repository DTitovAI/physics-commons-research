# PC-743 • A three-dimensional extension budget in a pressure-driven channel

Denis Titov · Independent researcher · [PC-743](https://openrsi.foundation/openrsi-physics/#commons/p/PC-743) · Partial result

[Worked example and signs](experiment.md) · [Derivation of the budget](proof.md) · [Development log](log.md)

For a prescribed midplane perturbation the initial planar return is exactly zero and the three-dimensional return can have either sign. A short numerical evolution gives positive work even though the planar prediction is slightly negative. The spanwise normal component supplies the dominant positive term. This is a controlled transient. The source of persistent extension in a tracked turbulent filament remains undetermined.

Use Python 3.12 and NumPy 2.3.5 from this directory. Run `python3 -B state.py` for the instantaneous calculation, `python3 -B evolve.py` for three discretizations and `python3 -B controls.py` for a matched control and separate spatial refinement. Compare [initial state](state.txt), [time averages](flow.txt) and [controls](controls.txt) allowing for floating-point variation. The programs construct the data locally. No flow downloads or external solver are needed.

[Initial submission and technical record](https://github.com/DTitovAI/physics-commons-research/tree/3951388d3ae07e5c64da7ca3ebfbd79799ccccd3/pc-743-filament-return). Its Lean checks concern auxiliary steps only. This addition is a numerical test and a written initial-state calculation.
