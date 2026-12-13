# PC-965 · Development evidence

[Technical trajectory](trajectory.jsonl) • [Proof](../proof.md) • [Tests](../check.py) • [Earlier verification record](../trace.jsonl)

The trajectory contains 31 selected technical records from the original interactive Codex run on 12 December 2026 UTC. Step numbers refer to the sequence of tool operations in the working extract and have gaps. Inputs are normalized. File writes and edits are represented as text and replacement pairs, searches as relevant queries and URLs, and some commands as identifying fragments. Outputs are excerpts. Step 37 has two entries for the write and the check in the same call. The chronology documents the development and the scope of the checks. It cannot by itself certify the proof.

## Reading the records

* Steps 2–22 cover the problem statement, literature, earlier PC-737 argument and catalog comparison. The earlier argument used directional information everywhere vorticity was nonzero.
* Step 23 records the proof draft. In the mass estimate the sign is clipped at the intensity threshold. This introduces a divergence error on weak values. The convex entropy controls its cost integrated in time. In the final comparison the ordinary stretching bound deals with large derivative norms first, so that the logarithm in the refined estimate can be bounded in terms of enstrophy in the remaining regime.
* Steps 26–34 contain the Lean draft, missing dependency, build, tactic diagnostic, edits and successful check. Step 37 contains the Python source and results for 4,290 chart points and 7,212 scale comparisons.
* Steps 42 and 66–80 revisit related work and record the supporting files. Steps 81–82 document the separation examples and final edits. Steps 85–86 revisit Lean and the verification operations.

## Reproduce

From the parent directory run `python3 -IB development/compare.py`. It reads the write and edit records, reconstructs seven files in memory and compares their bytes with this revision. It also compares the saved Python output and the Lean source digest. It does not run commands from the record. To run the actual checks follow the [guide](../README.md). Only seven auxiliary lemmas are formalized.

## Literature addendum after the original submission

[Lei, Ren and Tian, Corollary 1.6 and the paragraph following it](https://arxiv.org/pdf/2501.08976#page=4) allow much weaker angular control, but impose it on every nonzero pair of regular points at the same time in the cylinder. Here the modulus tends to zero with separation and is imposed only on pairs above the threshold. Their Theorem 1.1 also handles a threshold with a fixed direction in space-time. The hypothesis in the [proof](../proof.md) does not impose such a direction. These are different sufficient conditions. This comparison was added during review.
