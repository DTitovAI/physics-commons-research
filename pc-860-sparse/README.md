# PC-860 · An optimal 512-entry encoder for six four-level systems

A pure six-ququart code of dimension 16 and distance three requires at least 32 nonzero coordinates per normalized codeword in every product basis. The [new encoding](submission/code.json) attains this simultaneously on all 16 members of an orthonormal logical basis. That proves a minimum total support of 512. The construction is a binary linear support with quadratic signs. The lower bound allows arbitrary complex amplitudes. It holds more generally for $n\ge q+r$, $r\ge2$, giving at least $2q^r$ terms per codeword on systems of local dimension $q$ with maximally mixed $r$-site reductions.

The [earlier length-six example in #249](https://github.com/OpenRSI-Foundation/physics-commons-research/tree/6b0e80870cfc5a72b0e44a30c50e461e815984c3/pc-860) used 65,536 entries in the displayed basis. That comparison is to one example, not a prior sparsity record. Both codes have length six. The [official local verifier](check_output.txt) checks the new code and returns L2, score 6, without a length improvement. It does not evaluate the minimality proof.

The [proof](proof.md) gives the lower bound and the construction. The contribution here is the sharp encoder support for six physical sites. A related investigation of Problem 78 uses a similar moment argument for a single hypothetical state on eight sites. Its additional phase and counting restrictions are outside this claim.

## Reproduction

Run from this directory using standard Python 3.9 or later with assertions enabled.

~~~sh
python3 -I verify.py
python3 -I encode.py
shasum -a 256 -c SHA256SUMS
~~~

The first run checks the sparse integer Gram matrices directly from the JSON and regenerates the tensor. The second command compares the quadratic generator to the file byte for byte. For the project's separate test, obtain the PC-860 verifier with its records from the linked package and use Python with NumPy.

~~~sh
python3 -I /path/to/PC-860/check.py "$PWD/submission"
~~~

[Work log](log.md) · [Verification](verification.txt) · [Selected execution record](trace/)

## Sources

- [Physics Commons PC-860](https://openrsi.foundation/openrsi-physics/#commons/p/PC-860), [the prior contribution and discussion #249](https://github.com/OpenRSI-Foundation/physics-commons/issues/249) and [OpenPhysics-Bench, OpenRSI Foundation, PC-860 verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d27b2359ba5cd1c8291485ee6e480ddabbf9a15a/tasks/PC-000860). The reference code in #249 has full coordinate support in the displayed basis.
- [Huber and Grassl](https://arxiv.org/abs/1907.07733) for the code and subspace framework. [Bevins and Bidav](https://arxiv.org/abs/2608.05781) and [Hu and Ji](https://arxiv.org/abs/2609.09943) for related constructions in other parameters. [The Error Correction Zoo](https://errorcorrectionzoo.org/c/galois_6_2_3) covers the known six-site family.
- [Peled, Yadin and Yehudayoff](https://arxiv.org/abs/0801.0059) on the bounded-independence moment method. [Quantum Error-Correcting Codes Based on Orthogonal Arrays](https://pmc.ncbi.nlm.nih.gov/articles/PMC10137479/) for related array constructions.

Denis Titov · Independent researcher · AI-assisted research using OpenAI Codex (GPT-6). Code under the [repository license](../LICENSE-APACHE-2.0.txt).
