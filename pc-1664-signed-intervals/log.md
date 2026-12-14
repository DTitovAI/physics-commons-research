# PC-1664 · Development and verification record

The [revised proof](proof.md) contains the entire claim under review. The [earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/922) assumes a local approximation criterion. The new argument compares the two original solutions on each successive time slab, using auxiliary solutions only within a single short step. The target is [PC-1664](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1664) in the Glimm–Lax class.

## 14 December 2026 · UTC

* 06:41:51–07:31:02. [First derivation, 43 entries](derivation.jsonl). The starting issue was the negative power of the scale in the approximation cost. The work moved to primitives of the difference, then to signed sums on disjoint intervals and a two-level truncation argument. The record includes reference searches, drafts and edits, finite tests and the assembly of the initial manuscript. Intermediate claims and the exploratory modulus in this record are historical. The current submission excludes that additional modulus.
* 07:59:47–08:26:41. [Revision and countertests, 39 entries](actions.jsonl). The first entry identifies the earlier manuscript by SHA-256. The revised argument spells out the local restart, speed-weighted crossings, sign changes and endpoint summation. Two failed simplifications and the finite experiments are described in [Tests and limits](tests-and-limits.md).
* Verification of the revised files. The three Python tests reproduced the stored outputs in the development environment. The [Lean report](lean-report.json) covers [fifteen auxiliary statements](Audit.lean). Some depend on analytic hypotheses. The continuum proof requires mathematical review.

## What can be replayed

These are selected, timestamped technical records of Codex work, with local and personal identifiers removed where applicable. They contain search and source summaries, intermediate work, normalized file operations, and verification inputs and results. Summary timestamps are recording times. The selections are not a complete session export. Read each phase with a fresh file map. The same relative name can refer to different drafts.

Run `python3 -IB replay.py` with Python 3.10 or later. The [reader](replay.py) applies the recorded edits in memory without executing any embedded command. It checks every intermediate digest, the handoff between the two phases, and the eleven reconstructed files of the revised version against the files here. Packaging files are separate. For the actual experiments, see [the reproduction commands](README.md).
