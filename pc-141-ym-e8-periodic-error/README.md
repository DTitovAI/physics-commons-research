# PC-141 · YM-E8 · Signed periodic comparison

Denis Titov · Independent researcher · DTitovAI

[Full theorem and proof index](proof.md) · [Internal audit](audit.md) · [Technical log](log.md)

**Partial result.** Measurements at additional temporal lengths bound the signed difference between a prescribed periodic word and its ground reading. A first-atom test gives literal mesh limits under explicit hypotheses. A separate diagnostic for spectral isolation uses two normalized partition functions beyond the base. The physical estimates on the full family remain open.

## Distinctions and sources

* [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/), [YM-E8](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E8/), [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/) and [YM-A4](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A4/) specify the target, matching and reflection. The finite trace interpretation is background credited on the E8 page to Borgs and Seiler. I use the argument in the linked sections of #6341 for that input. No result is inferred from an inaccessible full text.
* [Huai-Ming Yu and Qingyun Qian, #4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762), [pinned proof](https://raw.githubusercontent.com/hmyuuu/OP/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md). The proof credits both contributors. Their unconditional plaquette results include growing separations on a shrinking physical scale. Section 9 already supplies the variance estimate with a ground probability and time filters. I use that starting point. Here extra empty-time lengths resolve a signed center, can give a vanishing radius even at nonvanishing variance, and address existence of the inner limit.
* [My YM-E9 submission #6341](https://github.com/OpenRSI-Foundation/physics-commons/issues/6341), [finite cuts](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/sections.md), [ordered pairings](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/proof.md) and [majority criterion](https://raw.githubusercontent.com/DTitovAI/physics-commons-research/ba5938d7b70adecfe60c049269c734fa6e3a7fb9/pc-141-ym-e9-ordered-pairings/majority.md). Those give nearby representatives using other hypotheses. The present result treats the native words, including products, with different inputs. Neither set of hypotheses is presumed to imply the other.
* [G. I. Rubtsov, #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096), [selection manuscript](https://raw.githubusercontent.com/rgbeast/ym-e10/ec5668bc8151bb25fd819328c6562914b4fa2aa6/selection.tex), and [my #6429](https://github.com/OpenRSI-Foundation/physics-commons/issues/6429) concern mixed readings and phase selection. Identifying the correct continuum phase is a further question. [I. Fedotkin, spatial separators](https://zenodo.org/records/25166286/files/ym-su2-spatial-separators-main.pdf) discusses thermal trace and pressure inputs for SU(2). I make no use of an unresolved physical pressure bound.
* The November [local observables](https://raw.githubusercontent.com/yang-mills-group/OpenAI-YM-20261104/c1bb5a5566b2bad9d593980d470439f815895317/lean/YM/Source/Construction.lean), [fixed-period statements](https://raw.githubusercontent.com/yang-mills-group/OpenAI-YM-20261104/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/FiniteVolume.lean) and [reflected fields](https://raw.githubusercontent.com/yang-mills-group/OpenAI-YM-20261104/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/LatticeFields.lean) are used to check the scope of the inputs. I read the statements and have no formal verification of this argument.
* Standard background includes [Gauss quadrature, DLMF 3.5](https://dlmf.nist.gov/3.5), [Hackett and Wagman on Lanczos matrix elements](https://arxiv.org/abs/2407.21777), [Huggins et al. on virtual distillation](https://arxiv.org/abs/2011.07064) and [Xiong, Ng and Hanzo on permutation filtering](https://arxiv.org/abs/2107.01458). The last three are comparisons of methods at abstract level. Spectral projection, compressed multiplication, power filtering and estimating matrix elements by spectral moments are established ideas. The proposed contribution is the signed bound tied to single-state weight, the literal ordered comparison, the isolation test and the quantified collision obstruction for this data model. No priority claim is made for the underlying algorithms.

## Reproduce

From this directory, with Python 3 and its standard library, run

    python3 -I -B levels.py
    python3 -I -B filter.py
    python3 -I -B limits.py

See [output](check_output.txt) and [selected verification runs](trace.jsonl). Rational checks use exact fractions. Floating controls use the tolerances in the script. No problem-specific checker is supplied. The [hash list](SHA256SUMS) covers the other files.
