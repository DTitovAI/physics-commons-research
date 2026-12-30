# Research log · PC-91451

[Proposal #14188](https://github.com/OpenRSI-Foundation/physics-commons/issues/14188) · [Zhang and Cui, pinned analysis](https://github.com/DelicateNorman/tensor-interaction-spectrum/blob/dac7f596586404cc4f38ea342b6e5fc6549181c9/proof.pdf)

I started with the phase reconstruction in the pinned analysis and lifted the kernel to a linear memory system. In the overlap region its constant Euler generator has two isolated nonreal exponents. An analytic elimination leaves diagonal terms depending on the scale product.

I tested whether a single exponent can supply two new moments at each even order. Direct expansions suggested it could. I then checked that the exponent is visible for all distributions by comparing the regular and Laurent solutions at the entrance and bounding the outgoing coefficient at infinity.

Eliminating the angular variables led to a finite recursion. Separating the two possible orders of insertion and reflecting the left vector puts the two columns on a symmetric grid. A summation by parts bounds the imbalance of its coordinates. This yields a uniform separation above the finite range.

The local calculation checks enclosures through index 600 and 2,047 finite determinants. It separately compares both columns at both roots with a direct expansion of (6) through order 20. The computation in [finite.cpp](finite.cpp) is part of the finite certificate. The analytic tail starts at order 4096. Run `python3 -IB check.py` from this directory. The full run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T15:54:51Z found the proposal and no separate competing answer to this statement. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. It is not a complete session export. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.
