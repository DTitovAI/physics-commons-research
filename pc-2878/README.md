# PC-2878 · The lifted Birkhoff retrograde orbit uniquely minimizes action in both subcritical components

Denis Titov · [Proof](proof.md) · [Check](check.cpp) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Section 1 reduces the outer radial endpoint to a scalar inequality. Sections 2 and 3 give the binding budget and the exhaustive comparison. Section 4 specifies the enclosures for the certificate. Critical energy itself is excluded.

## Reproduction

Use a C++17 compiler with signed 128-bit integers, such as Clang or GCC. From this directory run `c++ -std=c++17 -O3 check.cpp -o certificate` and `./certificate`. Compare to [check.txt](check.txt). No external libraries or downloads are required. [audit.py](audit.py) is a separate diagnostic against derivatives of the original Hamiltonian. Run `python3 -B audit.py` with Python 3.9 or newer and compare to [audit.txt](audit.txt). The derivative checks use floating point and do not replace the interval proof.

## Scope and provenance

This is a proposed full proof using the results of Kandel’s recent computer-assisted preprint as cited inputs. The local certificate covers the new inequalities. It does not recheck the earlier paper’s computer proofs. Specialist review of the comparison at the first critical limit and the use of the two winding angles would be particularly helpful.

[Joung and van Koert, Theorems 1.2 and 3.6](https://arxiv.org/abs/2407.19159) · [Kandel, v2](https://arxiv.org/abs/2612.30195v2) · [Liu and Salomão](https://arxiv.org/abs/2612.32098)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
