# Development record for PC-90495

Denis Titov, Independent researcher. OpenAI Codex assisted analysis, coding and writing. [Selected events](trace.jsonl) are recorded in UTC on 20 December 2026. They include the source statement, exploratory calculations, the first profile cover, technical revisions and test runs. Some searches, experiments, revisions and command output are omitted. The timestamps of notes are recording times. Earlier experimental code is superseded by [check.py](check.py). This is a partial technical record.

1. Compared with our earlier #4344. A fractional cut gives a single convolution kernel but also a positive correction at the cap. An inverse-time approach changes the error in both the launch and the cap estimates.
2. Tried advancing launch constraints and reserving a separate early loss. Such a reserve risks counting the same interval twice when profiles are recursively reinserted. Removed it and kept the earliest possible start given by the linear majorant alone.
3. Instead bound every earlier field value by both endpoint estimates for the *same* sheet. Numerical passes suggested voltage .73 in scaled units. Replaced those tests with integer upper sums including the extreme bins and both interfaces.
4. Localized the comparison in a clock that slows only on the union of intermediate-cell windows and includes the old cubic correction on small cells. Restricted the derivative estimate in the renewal argument to cells with small gap. This permits arbitrary ordering across the two outer size ranges.
5. Used separate rational lower sums as negative controls. The ordinary-speed intermediate-sheet test still fails, so the universal unit-rate question remains open. See [verification details](review.md).
