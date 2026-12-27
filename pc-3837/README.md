# PC-3837 · Heat conduction in a gas of colliding oscillators

An existence construction in classical hard-collision mechanics. For the three-branch interaction, fixed positive bath temperatures and every integer length $L\ge6$,
$$
 (T_h-T_c)/(L+13)\le J_L\le(T_h-T_c)/(L+1).
$$
The finite thermostats are deterministic, the oscillator meetings are autonomous and the empirical basin has full Liouville measure. The [proof](proof.md) includes all odd branch counts. The [insulated gas](insulated.md) addresses independent carriers. The [scope and source comparison](review.md) identifies prior solutions and the parts drawn from them, in particular the oscillator exchange and mixing method of [Purohit](https://github.com/ShivanshuPurohit/fourier-law-hamiltonian-crystal/blob/9188d42cfd8558e1b49efa2b609291cf9c8f5b90/submission/fourier.pdf). The result concerns [this existence question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003837/), with no claim about ordinary smooth anharmonic potentials or historical priority.

## Reproduction

From this directory use Python 3.10 or later with assertions enabled and the standard library. Run `python3 -I -B check.py` and then `python3 -I -B crosscheck.py`. Compare with [checks.txt](checks.txt). The first verifies finite algebra and local contraction tests. The second constructs event times on the unfolded track. Neither estimates conductivity by curve fitting. Review is by expert assessment.

[Work log](log.md) · [selected technical history](trace.jsonl) · [file digests](SHA256SUMS). The history includes a superseded attempt whose mixed-term check failed. The final proof is the folded gas only.
