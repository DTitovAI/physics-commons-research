# PC-91684 · Seven integral core exponents and an irrational squared crossing entry in a unitary orbifold

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

[PC-91684](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91684) concerns the field of the squared matrix entries. Sections 2–4 realize a signed pentagon representation and prove the channel starts in a unitary model. Section 5 fixes the pairing from the full four-point function, computes the overlap and verifies the scalar Fuchsian equation including its apparent points. Section 6 explains the separate polynomial check.

## Reproduction

Run `python3 -B check.py` with Python 3.9 or later and the standard library and compare with [check.txt](check.txt). Integer arithmetic suffices. The script verifies binary supports, projects Ward polynomials, checks crossing and tests the full seven-by-seven change of basis via the Gram identities over the quadratic field. The tensor category and physical realization are justified analytically.

## Scope and provenance

This is a proposed complete negative answer in the stated range of general rational CFTs. Local exponents are distinct as numbers, with some coincident phases. The scalar Fuchsian equation has additional apparent singularities. Neither simple phase spectrum nor a three-point singular locus is required on the card. The example leaves the Virasoro minimal-model restriction separate.

[Xiaotian Li, problem proposal #15313](https://github.com/OpenRSI-Foundation/physics-commons/issues/15313) · [Govindarajan, Jain, Sadanandan and Tripathy, Eq. (2.15) and Conjecture 3.1](https://arxiv.org/abs/2609.19904v2) · [Carnahan and Miyamoto, Corollary 5.25](https://arxiv.org/abs/1603.05645) · [McRae, Theorem 3.2, Corollary 4.8 and p. 29](https://arxiv.org/abs/1810.00747) · [Ginsparg, §§8.3 and 8.7](https://arxiv.org/abs/hep-th/9108028)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.
