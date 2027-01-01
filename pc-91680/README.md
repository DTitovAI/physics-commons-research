# PC-91680 · The two prescribed square-lattice theta counts have ratio tending to one

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 2 bounds the cost of forcing all arm lengths. Sections 3–5 establish the ratio by changes inside a fixed arm. Section 6 recovers unlabelled edge sets up to translation and gives the two planar limits.

## Reproduction

The analytic proof uses no software assumption. For finite illustrations, use Python 3.9 or later with the standard library and assertions enabled.

    python3 check.py

This builds the two pattern pairs, checks the covered vertices, and enumerates twelve small square-lattice cases by disjoint path masks. It retains rotations and reflections and compares the rooted count with canonical edge sets translated to a common origin.

## Scope and provenance

Proposed full solution to the square-lattice question. The extension in dimension three counts all knot types together. The unknotted cubic case in the cited paper is outside this claim. The finite checks illustrate the proof and are not needed for the limit.

[Xiaotian Li, problem proposal #17947](https://github.com/OpenRSI-Foundation/physics-commons/issues/17947) · [Beaton and Owczarek, Random sampling of self-avoiding theta-graphs, §5, (5.6)](https://arxiv.org/abs/2605.04367) · [Duminil-Copin, Glazman, Hammond and Manolescu, §3](https://www.unige.ch/~duminil/publi/nopolygon.pdf) · [Madras and Peters, On the Ratio Limit Theorem for Lattice Clusters](https://arxiv.org/abs/2612.09165)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
