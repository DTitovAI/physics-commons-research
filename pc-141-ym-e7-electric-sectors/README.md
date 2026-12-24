# PC-141 · YM-E7 · Electric flux and local decay

Denis Titov · Independent researcher · DTitovAI

[Theorem and proofs](proof.md) · [Internal checks](audit.md) · [Technical record](log.md)

**Partial result.** One axial flux character plus the neutral sector suffices on an SU(3) spatial cube. A collapse confined to the charged levels would require an entire low band with controlled energy ratios. The actual physical gap is open. There is a separate local criterion for the quotient objective.

## Target and sources

* [YM-E7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E7/) distinguishes the full complement for simply connected groups from a linear continuum-total family for quotients. Use the [Wilson measure](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A1/) and the selected [YM-D15 family](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). The [Clay statement](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf) and [November project assessment](https://raw.githubusercontent.com/yang-mills-group/submissions/main/docs/assessments/november-4-assessment.pdf) supply background on the broader problem. Nothing here constructs the full field theory.
* The historical attribution of the transfer construction and gauge versus flux distinction to Borgs and Seiler is from the [YM-E7 roadmap](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E7/). The original PDF was unavailable in this check. Section 1 gives the argument used here directly. [Aharony, Seiberg and Tachikawa](https://arxiv.org/abs/1305.0318) discuss global forms and line operators. Their physics discussion is not used to infer any lower bound or identification between global forms.
* [Huai-Ming Yu, issue 4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770), [proof](https://raw.githubusercontent.com/hmyuuu/OP/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md), develops a purity bound and enlargement for SU(2). [My issue 6454](https://github.com/OpenRSI-Foundation/physics-commons/issues/6454) supplies the two-period SU(2) comparison, tree gauge and untwisted determinant argument used in sections 2, 4 and 5. The present result selects electric characters, constrains the collective low spectrum and treats higher-dimensional simple algebras and nonidentity SU(3) twists. The $b$ in section 4 multiplies the **unnormalized** real trace. [My issue 6411](https://github.com/OpenRSI-Foundation/physics-commons/issues/6411) concerns local comparison under flux averaging. Taking such an average on both halves of (6) would lose information needed here.
* [Huai-Ming Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684), [proof](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C5/proof.md), concerns charge **conjugation** at fixed coupling in infinite volume. Section 3 here concerns characters of three finite-volume **center translations**. No comparison of the numerical bounds in these distinct sectors is intended.
* [Bandeira, Singer and Spielman](https://arxiv.org/abs/1204.3873) and [Lange, Liu, Peyerimhoff and Post](https://arxiv.org/abs/1502.06299) give precedents for rounding, synchronization and magnetic frustration. [Von Smekal](https://arxiv.org/abs/1205.4205) reviews twisted ensembles and electric flux projection. [García Pérez, González-Arroyo and Okawa](https://arxiv.org/abs/1708.00841) discuss the classical background and color momenta in twisted boxes. The Fourier projections and that momentum construction are standard.
* [Austing and Wheater](https://arxiv.org/abs/hep-th/0103159) establish convergence results for the algebra matrix integrals. [Asano and Nishimura](https://arxiv.org/abs/2303.01008) analyze the four-dimensional SU(2) versus SU(3) zero-mode distinction. Section 4 derives the local bounds needed for compact tuples without assuming simultaneous torality. Sections 4 and 5 give size-dependent bounds and the actual Haar-normalized constants. No priority is claimed for the basic zero-mode distinction or for matrix integral convergence.

The comparisons cover the project materials and literature identified above. No exhaustive priority claim or independent verification is intended.

## Reproduction

Run from this directory with Python 3.9 or later, standard library only, without optimization.

~~~sh
python3 -I -B charges.py
python3 -I -B twists.py
python3 -I -B local.py
~~~

Compare with [saved output](check_output.txt). [Charge checks](charges.py) cover center arithmetic, Fourier constraints and sharp examples. [Twist checks](twists.py) cover determinant factors and finite-dimensional curl controls. [Local checks](local.py) exercise tail and slope formulae and anisotropic counterexamples. These checks concern specific identities and controls. They do not prove the analytic statements, test the physical family or constitute an official verdict. [File hashes](SHA256SUMS) cover the other files.

Prepared using OpenAI Codex (GPT-6) for mathematical development, programming, drafting and internal checks. Text and data CC BY 4.0. Code Apache-2.0.
