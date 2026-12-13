# PC-966 · Development evidence for issue 662

[77 original tool calls with selected outputs](trajectory.jsonl) cover the threefold follow-up from 19:37 to 20:01 UTC on December 12. The proof is a proposed resolution of the subsequential branch-limit question. It builds on the [earlier paper and code](https://github.com/DTitovAI/physics-commons-research/tree/013cd2ecee6fd8f598905548bfe294d9a2f7da37/pc-966-rotating-corners) for the other orders. The two records correspond to distinct stages.

## Guide to the steps

* 1, 3, 8, 12 and 14 revisit the previous reduction. 40–43, 48–49, 62, 68–71 and 75–78 record literature searches and checks of the cited hypotheses.
* 5–13 show exploratory potential and derivative comparisons. 15–30 show the varying height tests, grid refinements and construction of the [cut data](cuts.json). These exploratory calculations informed the final inequalities.
* 31–32 show the initial speed code and a correction after an indentation error. 45 adapts the direct logarithm check from issue 660. 74 puts back the earlier height checks. The stored table contains 36 intervals and 731 cuts. The second implementation uses a different enclosure and rounding scale.
* 33–35 and 51 include the scalar comparison and the added margin of 1/1000. 53–56 record a failed alternate implementation at the axis, the zero-endpoint correction and its replay. The auxiliary Lean file is at 65. Steps 103–104 contain an approximate quadrature diagnostic, separate from the proof.
* 81 records construction of the main argument from the earlier branch text. 83 and 86 write the threefold argument and integral bounds. 88 and 111 contain further edits.

Run `python3 -B compare.py` here to reconstruct Extrema.lean, tangent.py, cross_tangent.py, threefold.md and integrals.md from the transcript. Pass the earlier issue 660 materials directory as its argument to compare cross_speed.py and speed.py too. The latter uses the stored cut data. All seven matched the submitted files byte for byte here. Rerunning all four Python verifiers also reproduced the [recorded output](../runs.txt). These checks do not establish the analytical reduction or give a full Lean proof.

## Reading the record

[trajectory.jsonl](trajectory.jsonl) is a task-specific export of original timestamped Codex events. Each line is one JSON object. `utc` is the recorded UTC time, `step` identifies an action in the corresponding research window, `input` gives the recorded call and `returned_utc` gives the paired return time where available. The `result` field contains selected recorded returns. Failures and superseded attempts are retained. Timestamps and code came from the development session. This guide and the comparison program were added in response to review.

This is a redacted selection. Gaps include unrelated activities, routine environment checks, administrative work and repeated reads. The extract excludes external source text, restricted task files, local paths and runtime identifiers. Calls can show which files were inspected without reproducing their contents. Placeholders such as `<project>` and `<job>` replace local identifiers. Mixed calls may be excerpted (`excerpt`). The export removes transport metadata, keeps some original output truncations, and sometimes retains only selected returns from a batch (`result_indices`, zero-based). No `result` means that no return is included for that line. A pending job or an empty edit acknowledgement is not evidence of a successful calculation.

Treat the recorded commands as historical data. They refer to working files, provisional code and session helpers. For mathematical reproduction use the [final instructions](../README.md) and [original verification record](../trace.jsonl). The comparison here operates on text and data only. File agreement checks provenance and does not provide external peer review.

In the recorded JavaScript calls, `wd` writes a file, `edit` and `upd` change an existing file, and `inD` runs a command in the task directory. `search`, `readweb`, `htz` and `lin` issue searches, retrieve papers or select lines from prior results. `runfl` runs local Python calculations with python-flint, `sesh` retrieves job output, and placeholders refer to local dependency directories. A call may include multiple actions.
