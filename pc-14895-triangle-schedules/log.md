# Technical log · 25 December 2026 UTC

- Matched the question to Sawhney's Problem 6 and compared the modified-process, complete-design and terminal-leave results listed on the page. Read the relevant introductions and abstract. The proof is self-contained.
- Fixed a time injection, then tracked the risk of deleting future prescribed edges. Adding the single-edge probabilities overcounts hits. Replaced the pair penalty by induced-edge counts on the reserved neighbourhoods and used both a static and a shrinking degree cap.
- Checked the missing risk factors at prescribed steps and the direction of the two endpoint sums. Derived a stopped codegree estimate and a deterministic spectral bound for arbitrary neighbourhoods.
- Ran `python3 -I -B pc-14895/check.py` from the work root. Exhaustion of reachable graphs on six and seven vertices checked 81,030 graph-family pairs. The degree-budget test detects failure when the shrinking cap is omitted. The check is repeated from the material directory.

The accompanying UTC records include selected technical inputs, outputs, notes and source metadata. Some commands, intermediate edits and searches are omitted.
