# Reproducing the percolation comparison

[Proof](proof.md) · [Problem 18](https://openrsi.foundation/openrsi-physics/#task-site-percolation-square) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/site-percolation-square)

**Target.** Determine the best possible lower certificate in the specified family of disjoint blocks of size at most 16. The contribution proposed for review is the upper bound over all templates. The absolute critical probability is not determined. No priority is asserted for the numerical fraction, the domino, or the limit restricted to that template.

## Search and checks

The classical starting point is J. van den Berg and A. B. Ermakov, [A new lower bound for the critical probability of site percolation on the square lattice](https://ir.cwi.nl/pub/1298), Random Structures & Algorithms 8 (1996), 199–212. I used the comparison as formulated in the task. The key message ratio is forced by saturating two forward inputs and a failed backward one. Taking a union event gives an obstruction, and two rays per cone attain the best rational value. The upper and lower rational tests are in [domino.txt](domino.txt).

Initial tests looked at the probability of a single contact, small trees of contacts, periodic strips and diagonal cuts. A single cut is too weak. The eventual argument uses the cone tests to force long straight runs, then bounds products of interface operators. A finite calculation for the surviving strips keeps all connected components at the frontier, including ones not yet reached. The second calculation checks the distribution of step counts separately and uses a hyperedge version of connectivity with the final filters turned off.

With Python 3.10 or newer, standard library only, run from this folder without optimization flags.

```sh
python3 -IB domino.py
python3 -IB strips.py
python3 -IB audit.py
```

The scripts read the supplied files without modifying them. To regenerate the example in a working copy use `python3 -IB domino.py --write`. Compare with [certificate.json](submission/certificate.json). The exact test of dominance is sensitive below ten to the minus seventeen. Approximate arithmetic is inadequate. See [strips.txt](strips.txt) and [audit.txt](audit.txt) for the enumerations.

Run the authorized OpenPhysics-Bench checker on the submission directory separately. [Local output](check.json) gives L3, 31.8685 and $302622287/543514296$. The checker tests a single construction. It does not certify the optimality argument.

## Provenance

The source cutoff for this task is 2026-11-03. Prior internal research informed the decision to pair reachability with an impossibility test. No earlier numerical result from that work is needed. At task selection the public catalog and later GitHub listing titles were visible, including a matching numerical result in the title of [issue 769](https://github.com/OpenRSI-Foundation/physics-commons/issues/769). The task program itself refers to a numerical relaxation limit. This was not a blind run. No competing computation files or finished certificate were downloaded or copied. The strip analysis, rational bracketing and construction were developed here from the comparison rules. Numerical coincidence should not be credited as a new lower bound. The priority of the unrestricted geometric exclusion needs review.

[Development record](trace.jsonl) is a selection of technical input, experiments, changes and tests. It includes unsuccessful checks and revisions. External programs and restricted task files are identified by references and hashes only. The two implementations are internal cross-checks.
