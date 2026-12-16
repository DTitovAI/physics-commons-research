# A phase-sensitive test of any unitary with fixed repeater pairings

Denis Titov · Independent researcher

**Proposed full written answer to [Physics Commons PC-2924](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2924) in the stated independent-source network.** For every $N\ge2$ and target unitary $U$, the reference and gate tests give a common product encoder and decoder. The normalized Choi infidelity to $U$ or one global conjugate is at most
$$
 \min(1,100000\,N(s^2+w)\epsilon).
$$
Here $\epsilon$ is the largest total-variation discrepancy of a tested distribution. The maximum input support $s$ and maximum Pauli coefficient sum $w$ of the pulled-back generators satisfy $s\le N$ and $w\le2^s$. No physical dimension appears. At fixed size the linear noise order is sharp. This worst-case coefficient can be large.

## Reading the argument

* [Network and test](test.md) specifies each wire, the ideal experiment, the settings and the correlations. Only the bypass and the gate route are needed. The physical station pairings are fixed. The input leaves have three binary settings. The output layer has two binary settings per site and one joint calibration measurement.
* [Proof](proof.md) aligns the complex orientations, bounds the real part of the input Gram matrix to second order in the vector error, and transfers the result to a pair of local interfaces built entirely on the reference run. No small-probability outcome is conditioned on.
* [Cost and converse](cost.md) covers Cliffords, bounded-depth circuits of bounded arity and a controlled-phase example. A depolarizing replacement rules out a uniform $o(\epsilon)$ loss guarantee.

## Relation to earlier work

[Sarkar](https://arxiv.org/abs/2508.20185) gives the ideal network construction. We use the layout of Fig. 2, adding a quantitative argument and a generator test for the gate. [Han, Bu, Gočanin and Yuan](https://arxiv.org/abs/2609.09836) give robust certification of Boolean-phase gates in a different arrangement. Their method avoids entangling measurements. The test here allows an arbitrary target and uses a joint output calibration.

The author's earlier [PC-2926 result, in particular Section 8](https://github.com/OpenRSI-Foundation/physics-commons/issues/341) already gives linear Choi infidelity for unitary targets in a network with switched calibration pairings, extra measurement choices and full corrected tomography. The present result removes the pairing switches. One GHZ setting with endpoint substitutions and the real Gram estimate replace them. Only the pulled-back generators are needed on the gate run. The two protocols have different resources. This work does not claim a new noise exponent relative to that earlier unitary special case.

Source independence and the routing assumptions in [Section 2](test.md) are essential. There is no claim that observed data alone exclude a hidden side channel, or that an inaccessible physical dilation has been certified.

## Checks

From this directory use Python 3.12 with NumPy 2.3.5 and, for the last command, Lean 4.35.0 with matching Mathlib in the project environment.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Gram.lean
```

See [development and tests](log.md), [numerical output](checks.txt), [auxiliary lemma report](lean-report.txt) and [selected development record](trace.jsonl). The official Lean package required authorization and could not be fetched (HTTP 401). The precise formal network in its `statement.md` could not be compared. Please assess the stated wiring against the public question. No official verdict or full `Solution.lean` is claimed.
