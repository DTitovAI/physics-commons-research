# PC-1815 · Limited dependence in joint preparation

Read [the proof](proof.md) and [scope and prior results](review.md). This is a mathematical extension of the earlier independent case. The [work log](log.md) and [selected technical record](trace.jsonl) describe its development.

Run `python3 -I -B check.py` with standard Python 3.10 or later and assertions enabled. Compare with [check.txt](check.txt). The [finite test](check.py) checks the discrete construction on two and three slots. The tests do not prove the general results.

[Solution.lean](submission/Solution.lean) keeps the [earlier source](https://github.com/DTitovAI/physics-commons-research/blob/6f7ce63242dc54dab5508b2ce075fb60a390a88e/pc-1815/submission/Solution.lean) and appends two auxiliary inequalities in the namespace DependentTests. These transport a product exclusion bound and a guessing bound through a given per-input perturbation bound. Run `lake env lean /absolute/path/to/submission/Solution.lean` in a Lean 4.35.0 project with Mathlib. Local compilation succeeded. The [official verifier output](check_output.txt) reports its unavailable runtime. The original file addressed one of the three registered targets. Neither the dependent-law representation nor attainment is formalized. Please assess the extension in the written proof. [Hashes](SHA256SUMS) cover the other files.
