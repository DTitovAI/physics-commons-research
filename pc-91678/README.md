# PC-91678 · The torsion maximum is closer to the altitude foot in every scalene nonacute triangle

Denis Titov · [Proof](proof.md) · [Check](check.cpp) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The analytic construction is in §§1–2. Section 3 reduces the comparison to two signs. Sections 4–6 justify the finite interval computation, including all error bounds and boundary limits.

## Reproduction

Use a C++17 compiler with signed 128-bit integers (Clang or GCC) and assertions enabled. From this folder run

    c++ -O2 -std=c++17 -Wall -Wextra -Werror check.cpp -o certificate
    ./certificate

The default invocation must exit successfully and report both margins greater than 1/2048. An unresolved box aborts the process. Any extra argument switches to point diagnostics. For an optional floating-point comparison, with SciPy installed and the compiler available, run

    python3 probe.py

See [the probe](probe.py) and [its output](probe.txt). The probe does not participate in the certificate.

## Scope and provenance

Proposed full solution to the stated nonacute problem. The longest-side localization uses Theorem 1.3 of the cited paper. The computer-assisted step in §§4–6 uses the included C++ certificate. The numerical probe is a separate diagnostic. The acute regime is outside the claim.

[Xiaotian Li, problem proposal #17944](https://github.com/OpenRSI-Foundation/physics-commons/issues/17944) · [Li, Xie, Yang and Yao, Conjecture 3 and Theorems 1.3–1.4](https://arxiv.org/abs/2406.04790)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
