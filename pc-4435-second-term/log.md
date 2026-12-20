# Technical development log

1. Read the card and compare the two different normalizations with the 2012 conjecture, the periodic thermodynamic limit and recent results in dimensions 2, 8 and 24. Select the smaller term above the integrability threshold. Check the exact scope of the registered all-range comparator.
2. First consider a direct lattice comparison on chart cubes. The leading error from simply ignoring the exterior of a patch exceeds the desired term. Extract the finite part by differencing the regularized continuum integrals. Retain the missing and image contributions separately.
3. Replace reliance on a known optimal lattice by a comparison with the infimum over cubic periods. Bound the first-variable discrepancy by dyadic boxes before averaging the second. Derive the count variance improvement. Use exact volume coordinates and isotropy to suppress the first variation. These estimates also informed the proof for PC-13130.
4. Check the loss from using independent tiles. The naive correction by mean absolute count error can be too costly. Use multiple copies and cap exchanges, differentiate the short and long ranges, and count all retired points separately from the registered counts. Apply the variance improvement in flat space first, on the sphere last.
5. Verify the power choices in an ordered field and test finite examples including adverse controls. The first Lean import was unavailable locally. Use the more general ordered-field version, then clear the variable-name warnings. The official comparator did not run to a mathematical verdict. See check_output.txt and review.md.

## Record scope

OpenAI Codex was used for mathematical analysis, drafting and tests. The [technical selection](trace.jsonl) contains dated source lookups, development notes, technical drafts and selected command results. Notes record their own creation times in UTC. This selection omits some queries, intermediate edits, explorations and outputs. Third-party text from the submission search is excluded. The latest files and [review](review.md) supersede earlier drafts. No full recording of the session is claimed.
