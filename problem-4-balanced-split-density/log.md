# Development log, 2026-12-22 UTC

The accompanying selection records modification times of the technical files. Research scripts ran under work and the completed checks are in this directory.

1. Considered how many incident edge pairs need each auxiliary letter. The data-only endpoint split with three of each letter gives a simple trivalent graph. The bound of four pairs per auxiliary only follows immediately without double cancellations. Ran python3 -B work/cliques.py. Large patterns survive incomplete tests on single positions. The search uses provisional pruning and supplies no proof.
2. Switched to a full neighborhood of a commuting pair sharing its entire two-position support. Ran python3 -B work/bundles.py. Of 300 lists on 14 local graphs, 90 survive the necessary extension test. Before testing extension a candidate with eight charges occurs. A bound of six on survivors suggests a ratio of two.
3. Constructed the paired horizontal cycles with a vertical rung at each position. Ran python3 -I -B cube.py and then the unmodified official program in its own directory with the absolute submission directory. Valid at ratio 2 and physical weight 4. Compared previous public result statements. No score improvement is sought.
4. Refined the estimate using square incidence at the charge centers. The four-charge stars require a separate leaf argument. The no-square test construction uses one auxiliary per split vertex. Ran python3 -I -B squarefree.py and the same program with the absolute calibration directory. Valid at ratio 3. Ran python3 -I -B capacity.py for the final finite proof and python3 -I -B stress.py for the residual-graph check, the structural hypotheses and both equality cases.

5. A separate control flipped the first stabilizer sign. The benchmark checker rejected the inconsistent group. The submitted example is unchanged.
