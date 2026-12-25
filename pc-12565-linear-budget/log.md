# PC-12565 work log

25 December 2026, UTC. Times below are minute-level labels.

- 10:28–10:31. Read the question and the free-chain formulation. Compared the ring, infinite line and fixed-count inputs. DataCite supplied the earlier linear cycle result after an unsuccessful Zenodo search. Checked the direct result for fixed numbers in Shmalo's Corollary 1.2. Targeted all dimensions.
- 10:31. Tested the weighted mass calculation. An untruncated second Green potential gave an exterior term with insufficient control. Switched to a triangular finite-time kernel with nonnegative exterior deficits. Recorded the correction in the technical notes.
- 10:34. Wrote the stack and cell argument. Ran python3 -I -B pc-12565/check.py. All 1,514 interior and rim coefficient pairs passed. Derived the joint cost using disjoint enlarged cubes and truncated martingale sums.
- 10:35. Added the geometric peak count, stopping rule and Poisson comparison. The supplementary stress12565.py trial checked 700 uncompleted or completed prefixes, including 626 still active. The command and output are selected in trace.jsonl.
- 10:39–10:41. Rechecked the issue inventory by title and body and audited the assumptions and quantifiers in review.md.

Reproduce the main calculation with python3 -I -B check.py in this directory. The mathematical result rests on the proof. The record includes selected source lookups, technical notes, command excerpts, outputs and snapshots. It is a partial export.
