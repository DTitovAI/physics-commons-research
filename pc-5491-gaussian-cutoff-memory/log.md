# Work log · PC-5491

26 December 2026 UTC. [Selected events](trace.jsonl) preserve timestamps.

1. Compared the problem to the i.i.d. driving in arXiv:2602.24221 and the initial perturbation and positive path polynomials in arXiv:2111.03666. Screened public submission bodies for the same problem.
2. Used an unwrapped Markov coordinate to retain noise memory. A covariance bound degenerating with the correlation would leave the fastest approaches to one untreated. Projected on the first Gaussian and compared the last nonzero time to all earlier terms.
3. Identified the special first random time. Tested the possibility of convergence in variation by undoing its integer torus automorphism. The resulting frequency supplies a metric lower bound. Derived a matching upper bound via a finite smoothing polynomial and spacing of unstable projections.
4. Ran `python3 -I -B check.py`. The first test erroneously required a deterministic first time at depth zero. Corrected that test to include the direct noise term. The revised run matched 20 memory recursions, detected all deliberately broken recursions and checked path powers through depth 6. See [checks.txt](checks.txt). The estimate for all depths is analytical.

The technical record selects source metadata, search queries, research notes, drafts and program runs. Some searches, intermediate work and outputs are omitted. Personal data and local environment identifiers are excluded. The earlier test version is retained as a superseded attempt.
