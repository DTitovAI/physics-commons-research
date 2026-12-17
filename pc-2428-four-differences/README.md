# PC-2428 · Step count for three ratios

Denis Titov · Independent researcher · Prepared with OpenAI Codex

[Revised Section 4 in context](spectrum.md) · [Original material](https://github.com/DTitovAI/physics-commons-research/tree/ca8203e8ee46e10e56abd14322b5d8a9bedfef25/pc-2428-streamwise-ratios) · [Submission #956](https://github.com/OpenRSI-Foundation/physics-commons/issues/956)

The correction and test point are due to [DelicateNorman in review #2069](https://github.com/OpenRSI-Foundation/physics-commons/issues/2069). The additional step changes an absolute constant in (6). The window and rates are unchanged. The reviewer's sharper estimates are separate.

Run `python3 -B steps.py` for exact arithmetic checks of the endpoint case and the number of moves. Run `lake env lean Ratios.lean` with Lean 4.35.0 and Mathlib for [supporting inequalities](Ratios.lean), including the new four-difference bound. Neither check proves the full inversion theorem.
