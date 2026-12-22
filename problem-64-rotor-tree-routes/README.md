# Problem 64 · Removing leaves and deciding strictness on trees

We consider classical ferromagnetic unit spins with arbitrary nonnegative interactions. The invariant second Griffiths inequality for every admissible pair of tests is equivalent to that property on the graph left after repeatedly deleting isolated vertices and leaves. All forests satisfy the inequality. On a connected tree at positive edge strengths, sharing a path edge gives strict positive covariance and disjoint path sets give independence. The dot products in a test may join any sites.

The [proof](proof.md) uses heat transitions, an averaged gradient identity, a mixture of heat times and an independent-rotation construction. The result is partial. General cyclic cores remain unresolved. No negative covariance is claimed.

## Reproduction

Use Python 3 with the standard library. Run from this folder.

```sh
python3 -I -B verify.py
python3 -I -B routes.py
python3 -I -B /path/to/check.py submission
```

Obtain the official checker from the [Problem 64 package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-on-rotor-griffiths2/tree/main/task). It checks a single four-site instance with positive covariance, L2 and zero points. See [check_output.txt](check_output.txt), [sources and internal checks](review.md) and [work log](log.md). The [technical record](trace.jsonl) contains selected development artifacts. It is incomplete and the final proof supersedes the preliminary notes.
