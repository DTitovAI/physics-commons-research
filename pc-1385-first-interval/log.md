# PC-1385 · Work log

21 December 2026. All event times in the [selected technical record](trace.jsonl) use UTC.

1. Compared the earlier bounds and isolated the zero response in the catalog assessment. A separate small-time estimate alone would not give the large-threshold constant.
2. Wrote the backward equations in remaining current, then expanded the square of the first moment. The affine Poisson potential and the true mean have the same constant source. Their difference solves a homogeneous equation.
3. Tested that homogeneous equation on the first waiting interval. Integrating its live density determines the inverse matrix in the trace test. Removing the common projection prevents double counting.
4. Split the stationary entropy calculation into opposite matrix elements. In a real driven qubit the grouped response vanished, while the resolved absolute response was about 0.26646. A direct rational recurrence gave the variance at threshold one as 163/18.
5. Compared with the elementary hazard bound. At eight the projected entropy estimate was about 0.02417 versus 0.0000280 for that baseline. The actual relative variance was about 0.14520. At one the order reverses. Added the scalar and overshoot checks.

The technical record contains selected public-source retrieval details, dated mathematical milestones, file snapshots and the command python3 -B check.py with its output. The milestones are technical summaries. The record is partial and omits earlier sessions, some searches, exploratory calculations, edits and other unselected actions. No independent verification of this submission has taken place.
