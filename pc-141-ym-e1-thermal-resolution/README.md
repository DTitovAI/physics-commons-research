# PC-141 · YM-E1 · Thermal data and the full finite transfer gap

Denis Titov · Independent researcher · DTitovAI

[Statement and proof](proof.md) · [Audit](audit.md) · [Technical log](log.md)

**Partial result.** An explicit choice of two time lengths gives an interval of prescribed physical width for the full excited gap from exact periodic partition functions at the target spatial regulator. The proof includes uniform inequalities and, separately, a fixed-size leading coefficient. A uniform physical lower bound for the actual family remains open. No new simulation data or continuum construction are claimed.

## Target and comparisons

* The target is [YM-E1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E1/) of [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/). See [YM-A5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A5/) and [YM-A10](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A10/) for the transfer prerequisites and [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) for the selected regulators. The [Clay problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) and [November assessment](https://raw.githubusercontent.com/yang-mills-group/YM/main/docs/assessment-1.pdf) concern broader existence, matching and spectral issues.
* [Huai-Ming Yu, issue 4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770), [pinned proof](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md), sections 1–3 and 7, is the direct predecessor. Its purity, two-level inequality and spatial enlargement argument include a lower bound on every larger rectangle from one input. Its discussion also credits earlier directional-transfer methods. The lower endpoint in (1) is that known input. The added ingredients here are the opposite endpoint with Wilson-specific constants, prescription (9), ordered equality (10), and weak-coupling estimates including (11). I do not claim priority for purity methods or for the observation that a fixed period can lose sensitivity.
* [Andrei Ursachi, Theorem 1](https://zenodo.org/records/25410008/files/A_Mass_Gap_Test_on_One_Wilson_Cube_2026-12-19.pdf) gives a sufficient fitted-length comparison. [Bhattacharjee et al.](https://hexagonmath.org/pdf/2610.00341v7) study a one-cube input using blocking. [Mihajlovic](https://arxiv.org/abs/2611.11534v1), including section 48, discusses transfer criteria and what remains to be shown. No such criterion is assumed verified. [Faizal and Shabir, preprint v1](https://arxiv.org/pdf/2606.19362v1) was consulted as background only. No mass-gap claim from it is used.
* [Asano and Nishimura](https://arxiv.org/abs/2303.01008) discuss degenerate vacua and the marginal four-dimensional SU(2) zero modes, with prior literature and numerical evidence for logarithmic effects. The logarithmic phenomenon is known. Here the group integral is controlled on both sides with the compact measure, and the leading coefficient of the shifted finite partition function is computed in that convention. For related Haar integration and stability estimates with different normalization and gauge group see [Faria da Veiga and O'Carroll](https://arxiv.org/abs/2205.07376). Section 5 does not rely on a perturbative expansion being valid uniformly near the commuting locus. No general priority claim for the coefficient is made.
* My [YM-E8, issue 6436](https://github.com/OpenRSI-Foundation/physics-commons/issues/6436) uses two ratios to resolve a top weight and separate levels under additional conditions. [YM-E9, issue 6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341) uses transfer kernels to compare representatives. The [YM-D10 comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) concerns connected observables. None of these is used as a physical bound on the first excitation.

## Reproduction

Run in this directory with Python 3, standard library only, with assertions enabled.

~~~sh
python3 -I -B readout.py
python3 -I -B trees.py
python3 -I -B constants.py
~~~

Compare with [recorded outputs](check_output.txt). The final displayed floating digits can depend on the platform. [readout.py](readout.py) uses rational moments with floating log tests. [trees.py](trees.py) uses integer elimination and includes an intentionally altered determinant. [constants.py](constants.py) checks conservative inequalities and numerically integrates the pivot expression. For file integrity see [SHA256SUMS](SHA256SUMS). The [selected reruns](trace.jsonl) are a partial technical record. These checks do not replace expert review.
