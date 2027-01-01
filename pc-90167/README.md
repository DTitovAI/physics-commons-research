# PC-90167 · Exact tolerance curves for two balanced stacks

[Proof](proof.md) · [100 blocks](submission/stack.json) · [1,000 blocks](n1000/submission/stack.json) · [Work log](log.md)

Both nominal constructions use only ordinary unit blocks. The respective reaches exceed 4.18448694 and 9.60903565. The [first](check_output.txt) and [second](n1000/check_output.txt) evaluator outputs cover those nominal designs. For the same two layouts we prove exact upper and lower limits for simultaneous position and weight tolerances. All displacements up to 0.0042 and 0.0086 respectively allow any independent relative weight errors up to 1/2200, including equality.

## Replay

Use Python 3.9 or later with assertions on. From this folder run

~~~sh
python3 -IB certify.py
~~~

Compare with [certify.txt](certify.txt). The script checks nominal forces, row gaps, the sharp table condition and all side inequalities over the continuum. No external package, previous template or optimizer is needed. To check the original nominal task, set TASK to the root of [Yue Ma's frozen task](https://github.com/yuema137/physics-commons-tasks/tree/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang) and run

~~~sh
python3 -BS "$TASK/verifier/check.py" submission
python3 -BS "$TASK/verifier/check.py" n1000/submission
~~~

## Attribution and changes

The [block model](https://arxiv.org/abs/0710.2357) is due to Paterson and Zwick. [Qingyun Qian](https://github.com/QingyunQian/OpenProblemHunter/tree/882d6915307fe1cbef5a05bf337604f78592bcd0/problems/PC-090167-block-overhang) and [Numaro.tech](https://github.com/unnir/pc-90167-overhang/tree/b3aa95d1d65895a40fd37c50f7a705f3bbecab6a) met the two reference targets earlier. Both numerical files here adapt **Numaro.tech, 2026**, [robust/n100](https://github.com/unnir/pc-90167-overhang/tree/b3aa95d1d65895a40fd37c50f7a705f3bbecab6a/robust/n100) and [robust/n1000](https://github.com/unnir/pc-90167-overhang/tree/b3aa95d1d65895a40fd37c50f7a705f3bbecab6a/robust/n1000), [licensed under CC BY 4.0](https://github.com/unnir/pc-90167-overhang/blob/b3aa95d1d65895a40fd37c50f7a705f3bbecab6a/LICENSE.md). We preserve the levels, contact graphs and nominal edge totals. We optimize new positions and moments, translate the arrangements and recompute the endpoint forces. The test of the full joint uncertainty region is new relative to those materials. The checker outputs include reference data from [Yue Ma's task and notice](https://github.com/yuema137/physics-commons-tasks/blob/8e323502f3275b90e9a379b25189616a9bbd108a/tasks/block-overhang/NOTICE).

Text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0). Third-party works retain their own licenses. [Technical record](trace.jsonl) is a selection. [Checksums](SHA256SUMS) cover the other files.
