# Discovery and reproducibility

## Inputs and prior results

The search takes only the authorized task input `files/targets.json`. I read the special source rules before deriving or looking for graph realizations. I did not consult published graph constructions for 110, 145 or 168, retrieve a graph catalogue, use an answer key or contact anyone for assistance. The public benchmark summaries identified numerical reference sizes, thresholds and known attainability. They were used to assess the task and compare outcomes. The graph search itself uses no published topology, edge list, code or construction. There is no reliance on later mathematical work for the proof.

The benchmark describes 18 and 25 as known minima for 110 and 168. It already notes that 21 is attainable for 145, and mentions a previous agent-generated lower-bound certificate for that case whose minimality claim it considered unestablished. I did not open that certificate. This work gives an independent route to the lower bounds, with checkable multipliers and an enumeration of the minimizers across six functions. Meeting a benchmark milestone alone does not establish novelty.

## Construction

I first looked for terminal subsets whose target was smaller than the sum of their singletons. I found no such pairs. Up to complements, the only exceptions were four to six triples. Their chosen minimum sides provide short bit labels for internal vertices. The uncrossing step in [the proof](proof.md) deletes impossible edges. The search uses the resulting finite graph with a nonnegative variable for each remaining edge. It imposes equality on the designated tight cuts, then asks for flows between the two sets of terminals. If the flow falls short, the two extreme residual cuts supply new inequalities.

For 110 and 168, minimizing total weight yielded the final witnesses. For 145, 146, 180 and 181 the initial linear searches gave 24, 20, 23 and 22 edges. I introduced binary edge indicators and minimized their sum, obtaining 21, 18, 19 and 21 edges. For 145, 146 and 180, separate linear optimizations bounded the edge capacities before binary search. For 181 a trial weight cap of two sufficed to find a witness. No such artificial restriction enters the lower bounds.

For the proof I optimized each possible edge capacity on the full reduced host using lower cut inequalities and proved tight equalities. I then minimized a weighted sum with coefficients reciprocal to the positive caps. The costs on edges proved absent are free. This gave a sharp bound for every case. I recovered rational multipliers from the LP duals. Where that failed to check exactly I solved a separate dual feasibility problem, minimizing weighted absolute multipliers at the desired bound. All reported certificates are integral after clearing denominators. The verifier trusts neither solver nor rounded bound. The supplied multipliers suffice to replay the proof without repeating optimization.

## Commands

Use the [Problem 10 package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/rep-p3-holographic-6party-v2) locally. Set `INPUT` to the authorized file `environment/task/files/targets.json` and `CHECK` to the original `tests/check.py`. Run from this directory. The recorded search used Python 3.12.14, HiGHS via highspy 1.12.0 and NumPy 2.2.6, with one solver thread and fixed pseudorandom seeds.

```sh
python3 -m pip install highspy==1.12.0 numpy==2.2.6
python3 -B search.py "$INPUT" --fresh > /tmp/rebuilt-graphs.json
cmp submission/graphs.json /tmp/rebuilt-graphs.json
python3 -I "$CHECK" "$PWD/submission"
python3 -B verify.py --targets "$INPUT"
python3 -B classify.py --export /tmp/rebuilt-minimizers.json
cmp minimizers.json /tmp/rebuilt-minimizers.json
python3 -B replay_checker.py "$CHECK"
```

The `--fresh` route reads no precomputed certificates or submitted graphs. Omitting this flag reuses just the proved capacity caps for three of the searches. Different LP builds may choose other optimal representatives. In that case verify the returned graphs using the task checker. The last command separately runs the original checker on every classified graph and on one deliberately changed weight per ray, in temporary directories.

The raw `check.py` output is preserved verbatim in [check_output.txt](check_output.txt). The benchmark can rescale points separately. The theorem concerns arbitrary finite networks representing these six functions. It makes no statement about a characterization of the entire entropy cone.
