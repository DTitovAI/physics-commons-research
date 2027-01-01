# PC-91711 · A uniform top interval at the sharp multiqubit power, equality cases and conditional decompositions

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 2–4 treat the top interval and characterize the equality states. Sections 5–6 give sufficient conditions for general cuts, an open set of examples and an obstruction to a row-budget proof.

## Reproduction

Run "python3 -I -B check.py" with Python 3.9 or later, standard library only and assertions enabled. Compare stdout with check.txt. The two ceilings should be 985337 and 981874 in millionths, both below 986000.

## Scope and provenance

The unrestricted conjecture remains open here, including general two-versus-three cuts. The matching step relies on Theorem 1 of arXiv:2611.40180. The local interval check verifies scalar bounds only. It does not verify the external preprints.

[Xiaotian Li, problem proposal #17972](https://github.com/OpenRSI-Foundation/physics-commons/issues/17972) · [Dong, Aziz, Song, Ye and Wang, p. 4 and supplement](https://arxiv.org/abs/2612.28570) · [Dong, Song, Ye, Adesso and Wang, Theorem 1](https://arxiv.org/abs/2611.40180) · [Fei Chen, adjacent question on tangles, abstract only](https://doi.org/10.5281/zenodo.25719890)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
