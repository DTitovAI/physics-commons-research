# Technical work record

## Scope

The earlier two-cube comparison in [#4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310) left the needed input at coupling 10 open. The end of §4 of [the proof for #5945](https://github.com/Greyyy-HJC/PC-141-R11/blob/82c5114c145f156ba72a2053c09a066224be8a27/proof.md) isolates a separate constant-order uncertainty in the denominator of the cutoff prescription. This work targets that uncertainty.

## Three steps

1. Bound the integral with one omitted face by counting two neighborhoods. Retain the weights of the four parallel translates separately. Allow the two-edge overlap at period four. This gives (5).
2. Test the lower bound with the highest spin inside four nearly equal labels. A single route misses the entropy of the split. Four traces alone lose the desired spin constraint. A projected insertion and rotation of the marked seam give (10) with the same linear coefficient as (5).
3. Compare finite traces, then take the time limit at fixed spatial size. Estimate ordered eigenvalues from a differentiated slab. Check equality in the fixed-offset law separately and test the limits of the gap inference in the [audit](audit.md).

## Records

The [selected record](trace.jsonl) comprises three verification reruns with UTC timestamps, arguments, script digests, exit codes and outputs. The [output file](check_output.txt) presents the same results. This selection omits the original searches, intermediate and failed attempts and drafting history. This narrative summarizes mathematical steps and does not supply a full original trajectory.
