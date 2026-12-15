# Development log

2026-12-15, UTC. The [technical selection](actions.jsonl) contains source metadata, construction code, successive proof drafts, direct enumerations, a failed import and its correction, and local checker results. It preserves the original event times. Private paths are redacted where present. This selection of research operations has bounded outputs and is not a complete session export.

- 18:55–19:01. Reviewed the model and public literature. Constructed the ring and checked its sixteen heralds giving 1/128 with the local benchmark program.
- 19:01–19:13. Extended the cycle argument from prescribed pairs in the retained block to arbitrary retained mixing for covered records. Used polynomial derivatives on subspaces and the common pairing across records. The main proof states the precise hypotheses.
- 19:18–19:21. With a balanced retained Gram, excluded row supports other than four and eight. Tested 6,560 candidate rows on each of two states. The fully populated example of Section 4 of the supplement gives one success of probability 9/131072.
- 19:22–19:25. Established the incompatibility of the two support sizes in one success using an injective lifting map and the form of its complementary cubic. Independently checked 6,144 mixed pairs by direct rational elimination. The first isolated invocation failed to import the local helper. The corrected script loads the specific helper by path. Verified the bound at 44 percent and checked why it alone does not suffice at 44.1 percent.
- 19:29. Replayed the witness and independent checks. The [instructions](README.md) give all script commands. The official program, separate from the local test with the same filename, checks the ring only.
- Publication preparation. Compared against D41 and D42. We added explicit attribution and highlighted the strict deficit implied by the joint bound. See [sources](sources.md) and the [latest local checker result](check_output.txt).

Run `python3 -IB replay.py` for a reconstruction of the text edits. The circuit is separately reproducible with the generator. Earlier drafts in the technical record precede the publication comparison.
