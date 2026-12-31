# Research log · PC-91469

[Proposal #14292](https://github.com/OpenRSI-Foundation/physics-commons/issues/14292) · [Zhang and Cui, original proof](https://github.com/DelicateNorman/two-hanging-spectra/blob/39e5c228cacd36ef7781bd2c934699d5c0bdab1d/proof.pdf)

Zhang and Cui give the endpoint conditions and local rigidity in fixed finite deformation families. [Submission 15367](https://github.com/OpenRSI-Foundation/physics-commons/issues/15367) gives five crossings near uniformity, or eight under reflection symmetry, with specified smallness and finite data. This proof excludes whole classes at arbitrary amplitude using the complete spectra. The finite change consequence in the third class concerns norming data in both directions.

I checked the endpoint identities and the prior finite-mode results. I moved to squared half-travel to compare the two mass maps. Zeros and preimages of one restrict continuation of the reversed coordinate.

To distinguish real analyticity from global continuation I built a triangular transmutation at the singular endpoint. Analyticity of its inverse along the lower triangle yields decay of the norming shifts. The strength of this conclusion supplies a domain along the positive ray.

The signed Gram determinant must vanish by a negative norming shift and a long-interval test. I checked the possible cancellation in the mass at that first zero. The two orders for the zero-energy solution force either fractional local behavior or incompatible inverse branches. The last section separately treats faster decay in both orientations.

The paper contains the analytic proof. The finite algebra checks cover 528 unit right-hand sides, 24 regular power-series solutions through degree 16 and nine signed Gram models. They do not certify the analytic continuation. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T19:37:59Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection containing UTC research notes, source comparisons, draft snapshots and the inputs and output of the local checks. Coverage is limited to the selected technical events. The full session is outside this selection. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Checked the derivative of the factorization and the value at zero separately. Corrected the proof of the higher-multiplicity case following [u9lyfish’s sign correction in §7](https://github.com/OpenRSI-Foundation/physics-commons/issues/15509#issuecomment-8233683266). The original numerical checks also replayed.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.
