# YM-E11 · Global flux averaging and the local flatness constraint

[Main results and proof index](proof.md) · [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E11/) · [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/)

This is a partial mathematical contribution to the optional cover-to-quotient comparison. The first estimate addresses global twists. The second set of estimates quantifies a different operation, imposing flatness on otherwise independent plaquette marks. The last statement gives a sufficient comparison at the two prescribed Wilson endpoints. It leaves a dynamical estimate open.

## Earlier work, credit and scope

* [Aharony, Seiberg and Tachikawa, arXiv:1305.0318](https://arxiv.org/abs/1305.0318) give the physical context for local operators and distinct global choices in four dimensions. The expectation about local correlators on flat spacetime is prior. Our conditions concern particular Euclidean regulator limits.
* [de Forcrand and Jahn, hep-lat/0211004, especially §§2–4](https://arxiv.org/pdf/hep-lat/0211004) discuss coclosed twist sheets, the SU(2) sum over fluxes and the distinction from an unconstrained SO(3) Villain ensemble. [Sulejmanpasic and Gattringer, arXiv:1901.02637, §5.2](https://arxiv.org/pdf/1901.02637) describe gauging the centre of SU(N) with a plaquette field and cube constraint. Those constructions precede this note.
* [Kanazawa, arXiv:0808.3442, Lemmas 1–2 and Theorem 2](https://arxiv.org/pdf/0808.3442) gives twist operators, their projections, reflection estimates and a Tomboulis–Yaffe inequality. Our use of site reflections and flux projectors follows this established method. Here we compare reflected local products simultaneously for all six fluxes, then bound the limiting change of the phase law.
* The elementary cube in a surface expansion is standard. See e.g. [Helsinki lattice lectures, §7](https://www.mv.helsinki.fi/home/rummukai/lectures/lattice/notes/l049-052.pdf) and [Forsström, Lenells and Viklund, arXiv:2001.07453, §5.3](https://arxiv.org/pdf/2001.07453) on minimal vortices with both orientations counted. The extremal assertion here optimizes a **conditional** SU(3) likelihood over every background link configuration. Its two expansions have different homology conditions. We prove the needed count directly.
* [Rubtsov #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) and the [corresponding analysis](https://github.com/rgbeast/ym-e10/blob/ec5668bc8151bb25fd819328c6562914b4fa2aa6/phase.tex) concern mixed-to-selected spectral estimates on a specified family. Part 2 here compares two limiting measures obtained with and without averaging central flux. The support corollary uses continuity and does not construct the physical family.
* [Titov #6358](https://github.com/OpenRSI-Foundation/physics-commons/issues/6358) compares periodic volumes under a purity condition. Here the volume is fixed when the flux estimate is made. [Titov #6396](https://github.com/OpenRSI-Foundation/physics-commons/issues/6396) concerns precision at short time in a stress test. The spin-two route includes [Hollenbeck #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693), [Ragin #4925](https://github.com/OpenRSI-Foundation/physics-commons/issues/4925) and [Rubtsov #5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218). The proofs here do not assume a spin-two inequality. They use reflected products, a finite character expansion and a total family for the final spectral test.

The estimates are offered for comparison and verification. No general priority assertion is made.

## Reproduction

Use Python 3.9 or later with assertions enabled. No external libraries or network access are needed.

~~~sh
python3 -I -B reflection.py
python3 -I -B pivots.py
python3 -I -B surfaces.py
~~~

[Exact and numerical controls](audit.md) · [Output](check_output.txt) · [Technical record](log.md) · [Verification reruns](trace.jsonl) · [Checksums](SHA256SUMS)

There is no official program for the mathematical verdict. The scripts check finite illustrations and implementation identities. The continuum statements are conditional arguments in the proof files.

Denis Titov · Text and data under CC BY 4.0 · Code under Apache-2.0.
