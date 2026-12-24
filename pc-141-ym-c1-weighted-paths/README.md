# Uniform full-link Poincaré bounds for SU(2) through βW = 1/√2

Denis Titov · Independent researcher · [Physics Commons PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-C1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C1/)

The [proof](proof.md) concerns the Wilson measure in four dimensions at fixed lattice spacing, with the unnormalized Hilbert–Schmidt metric and arbitrary smooth functions of all links. Every period is even and at least four. Signed, spatially varying plaquette coefficients are allowed within the indicated cap. The result covers the requested interval. It is partial progress on PC-141. No continuum construction or physical mass gap is claimed.

| Cap on the absolute half-trace coefficient | Upper bound in [Zhang](https://github.com/OpenRSI-Foundation/physics-commons/issues/4230) | Upper bound here |
|---:|---:|---:|
| 0.50 | 8 | 4.5 |
| 0.60 | 60 | 10 |
| 0.70 | 3500 | 250 |
| 0.705 | — | 900 |
| 1/√2 | — | 2500 |

These are sufficient constants. Their ratios do not measure changes in a physical relaxation time.

## Comparison and attribution

- [Zonglin Di, 4206](https://github.com/OpenRSI-Foundation/physics-commons/issues/4206) gives full-link Poincaré bounds through 0.68 on even tori with minimum period 18 and covers 0.50 with minimum period four.
- [Jinbo Zhang, 4230](https://github.com/OpenRSI-Foundation/physics-commons/issues/4230) provides the main analytic inputs. The [pinned manuscript](https://github.com/powerofjinbo/su2-wilson-inequalities/blob/d367744c4048d58e2340927e223a508d4dc94a5d/submission/full_space_su2.tex) also treats logarithmic Sobolev inequalities. Here the extension is for Poincaré. The main changes are a field moment weighted by earlier responses, a sharper use of the conditional fourth moment, a length-16 count and averaging complementary splittings.
- [Bo Chen, 4256](https://github.com/OpenRSI-Foundation/physics-commons/issues/4256) addresses 0.55 with additional boundary, mixing and uniqueness statements. [Submission 5635](https://github.com/OpenRSI-Foundation/physics-commons/issues/5635) uses another method and includes odd periods in a smaller range. Those additional geometries or conclusions are outside the present claim.
- The block also cites [Sonny, 2026](https://zenodo.org/records/24592592) for a claim through 0.5325 on large cubes. This comparison uses the catalogue description. That claim is not an input to this proof.

## Reproduction

Run from this directory with Python 3.9 or later, standard library only, assertions enabled.

```sh
python3 -B walks.py
python3 -B verify.py
python3 -B audit.py
```

The first command regenerates [walks.json](walks.json) from scratch. In its output, each line gives the initial dart code, length, number of occupied cover states, cover return count, uniform return bound and optional maximum-entry bound. The second script checks the scalar comparisons with exact fractions. The third makes separate finite checks described in [log.md](log.md). See [check_output.txt](check_output.txt). The scripts verify arithmetic and finite tests. The analytic argument, including the input lemmas, requires mathematical review.

OpenAI Codex (GPT-6) assisted with the derivation, software, writing and internal checks. The [technical extract](trace.jsonl) contains only a timed replay of the three local checks. It is a partial record and does not document the full discovery session.

Text and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Linked external works remain subject to their respective licenses.
