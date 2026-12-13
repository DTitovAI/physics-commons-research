# Work and verification record

13 December 2026 UTC. Interactive mathematical development with OpenAI Codex (GPT-6), public-source comparison and local verification. The submission is a written proof proposal. The [project card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) specifies expert verification.

## Development

* The direct two-wave test produces a slow vertical mode after pressure projection. The short-time relative-energy comparison in [the diagnostic](beat.md) illustrates the failure of the old rescaling for these data.
* The moving angle cancels common fast drift. Differentiating the compressed divergence revealed the need for both terms of $C$ in (4). The uncompressed chain rule and (10) track the parts lost by cutting the slow index. The physical comparison uses an exactly solenoidal field.
* The weaker, integrated estimate (13) tracks the effect of omitted data over the initial heat layer. It yields a large-scale forecast and also controls the accumulated phase. We used a covariance-preserving kernel construction, a projected fast reference wave and moment-matched positive shear laws to test the limits of that forecast.
* For the final spectral test, the two side frequencies go to opposite sides of a single ball. Projection first and expansion of the squared norm second are essential in (27).

## Local checks

From the directory containing this file run the following commands with Python 3, standard library only, with assertions enabled.

```sh
python3 -IB pressure.py
python3 -IB check.py
python3 -IB shell.py
```

[Recorded outputs](checks.txt) include 45 noncommuting rational projection examples, 108 signed Fourier convolution tests, 24,832 sign histories for finite kernels, 3,321 kernel coefficient identities, and 69 rational shell-expansion tests. The finite matrix pressure test compares two ways to differentiate the constraint. The last test expands the phase through degree eight before taking a sharp energy cut. It also tests the two discrete shear laws of Section 9 including their first three moments and 405 precision inequalities.

For the scalar lemmas use a Lean environment with Mathlib at the revision in [the Lean report](lean-check.json). Run `lake env lean Phase.lean`. The file contains 17 auxiliary statements. It does not formalize the PDEs, analytic estimates, law comparison or full theorem.

## Limitations and technical record

[The development file](trace/trajectory.jsonl) is a redacted selection of technical tool inputs and outputs in UTC. It includes search inputs, selected source URLs, initial manuscript sections and program drafts, subsequent edits, and test results. Local paths, runtime identifiers and private details have been removed. The entries preserve original drafts where indicated, including superseded calculations or wording. The files linked from the theorem are the final text. The selection does not purport to be an exhaustive session record.

The checks support local identities. They do not constitute an external review. In particular, Sections 2–4 require review of the analytic weights, divergence correction, exponential stability budget and integrated difference norm. Sections 6–8 require review of the separation of the two information models and the order of limits.

