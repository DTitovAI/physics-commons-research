# Development record

19 December 2026, UTC. [Selected technical events](trace.jsonl) record technical observations, file versions and checks. The exact time of a note need not be the time of the first calculation.

* 20:28–20:31. Read the admissibility rules and sign test. Consulted the two pre-cutoff abstracts linked in the README. Derived the pinned transverse field determinant term and the first non-Gaussian coefficient. At zero transfer the latter becomes a sum of squares. Integrated the two supports when it also vanishes. Counting the boundary sites leaves one disjoint case on eight sites.
* 20:33–20:35. Reduced products by cumulants and treated cut vertices by block paths. Derived the pair-forest law at finite strength. The first version required disjoint link insertions. The independent three-dimensional radial calculation gave the first terms 1/4, 1/64 and 1/1024 times powers three, four and five of inverse strength. The benchmark returned positive intervals on all four auxiliary controls.
* 20:42. Fixed the cold and disjoint-link manuscripts and their tests before the administrative scope comparison. Internal overlap powers alone overlap our previous work. The earlier exposure and comparison scope are disclosed in the README.
* 20:43–20:44. Tested the remaining shared-link obstruction from the first manuscript. Termwise multiplication fails for the falling factorials. Separating their masses from the normalized tilted distributions allows repeated, shared insertions on dense links. A direct scalar reduction and the official checker passed on the four-site example. The official result is positive and worth zero points.
* 20:44–20:47. Scanned the two asymmetric four-site coupling lists in three dimensions of spin space (3, 5 and 11). Integer tests certified 131,670 positive numerator lower bounds. Repeated the five official checks and local arithmetic. See [the scope audit](checks.md).

```sh
python3 -B check.py --controls
python3 -B shared_test.py
python3 -B screen.py
```

The external program was run separately with the primary submission and each of the four control directories. The recorded tests include the command name normalized to official-task-check.py and the output. Original verdict files retain the timings of the first runs. The selected record is not a complete session export. It omits some retrievals, intermediate edits, administrative comparisons and command outputs. Machine-specific paths and the gated task package are excluded.
