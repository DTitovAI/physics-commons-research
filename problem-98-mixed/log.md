# Work and source record

The investigation was directed by Denis Titov with OpenAI Codex (GPT-6) for searching, implementation and reproduction. Times below are UTC on 5 December 2026.

- 11:55 onward. Continued the existing result on sparse triplet components, implementing finite clusters spanning multiple planes and columns.
- 12:19. The original checker confirmed the ten-spin unrestricted control at 0.567661, and four rational test directions established an upper bound for that particular local form.
- 12:23–12:47. Full two-dimer proofs passed at 0.591, 0.594 and 0.59475. The public thread for comparison reported 0.5958018. Before constructing the three-dimer search we had read its description mentioning a six-site three-dimer gauge. We used the public numerical result for comparison and disclose the shared design idea. The previous author's certificate, author code and search inputs were never downloaded. No external benchmark solutions were imported.
- 12:41 onward. Implemented spectator-projector conditional exchanges and compared several fragments. The selected 20-spin fragment has 80 additional coordinates. The search stopped after 61 iterations. Its floating-point lower estimate was 0.5966725490. It is the rational value 11933/20000 that was verified.
- Exact replay rebuilt the physical matrix from Pauli words, bounded every integer product and tested all 64 residuals. The program separately checks all small periodic boxes and compares every matrix entry of a ten-spin test to a direct physical-spin construction. The endpoint file returns a size-budget verdict from the original checker, while the ten-spin control passes.

The public comparator is dated after the frozen task’s cutoff of 25 November 2026. This supplement documents open follow-up research and the provenance of the conditional terms. [Source comparison](https://github.com/OpenRSI-Foundation/physics-commons/issues/95#issuecomment-7395686942) · [Reproduction commands](README.md) · [Run events](trajectory.jsonl)
