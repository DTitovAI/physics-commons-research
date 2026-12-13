# PC-966 · Development evidence for issue 660

[132 original tool calls with selected outputs](trajectory.jsonl) cover the December 12 work from 18:28 to 19:11 UTC. The claim at this point covered orders four and higher. The threefold case had a height bound and a remaining alternative. The [later submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/662) addresses that alternative separately.

## Guide to the steps

* 5–16, 19–36, 65–71, 75, 113–122, 125–136 and 188 record literature searches and inspection of the branch, corner, regularity and comparison results. Some searches compare a related two-patch question. This export concerns the single-patch problem.
* 44–62 show the one-layer tests, attempts with dual bounds and iteration, and exploratory comparisons. 67–90 include tests at two heights on different grids. 111–114 and 159–167 explore constraints for order three.
* 92–102 build and test the height and speed checker. The text at 123 contains the branch argument. 133–134 add the finite comparison and its estimates. 144–149 develop the auxiliary Lean statements. The unsuccessful direct-log run at 151 and the weighted endpoint correction at 152 show why the final replay uses the cell weights.
* 169–173 add the 38 threefold height cuts, adjust the coefficient bounds, and write the separate threefold reduction. 177 removes an exploratory scan. 180 records further edits to the mathematical argument.

Run `python3 -B compare.py` here. The comparison reads the recorded file writes and patches as text, reconstructs bounds.py, replay.py, Bounds.lean and three.md, and compares them byte for byte with the filed versions. All four matched locally. Both finite verification programs were also run again and matched [bounds.txt](../bounds.txt) and [replay.txt](../replay.txt). The Lean file contains auxiliary statements only. No full formal proof is asserted.

## Reading the record

[trajectory.jsonl](trajectory.jsonl) is a task-specific export of original timestamped Codex events. Each line is one JSON object. `utc` is the recorded UTC time, `step` identifies an action in the corresponding research window, `input` gives the recorded call and `returned_utc` gives the paired return time where available. The `result` field contains selected recorded returns. Failures and superseded attempts are retained. Timestamps and code came from the development session. This guide and the comparison program were added in response to review.

This is a redacted selection. Gaps include unrelated activities, routine environment checks, administrative work and repeated reads. The extract excludes external source text, restricted task files, local paths and runtime identifiers. Calls can show which files were inspected without reproducing their contents. Placeholders such as `<project>` and `<job>` replace local identifiers. Mixed calls may be excerpted (`excerpt`). The export removes transport metadata, keeps some original output truncations, and sometimes retains only selected returns from a batch (`result_indices`, zero-based). No `result` means that no return is included for that line. A pending job or an empty edit acknowledgement is not evidence of a successful calculation.

Treat the recorded commands as historical data. They refer to working files, provisional code and session helpers. For mathematical reproduction use the [final instructions](../README.md) and [original verification record](../trace.jsonl). The comparison here operates on text and data only. File agreement checks provenance and does not provide external peer review.

In the recorded JavaScript calls, `wd` writes a file, `edit` and `upd` change an existing file, and `inD` runs a command in the task directory. `search`, `readweb`, `htz` and `lin` issue searches, retrieve papers or select lines from prior results. `runfl` runs local Python calculations with python-flint, `sesh` retrieves job output, and placeholders refer to local dependency directories. A call may include multiple actions.
