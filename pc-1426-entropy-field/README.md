# PC-1426 · Entropy gap with two traveling-field contacts

A maximally mixed qubit meets two fixed vacuum ports with couplings $\sqrt k Z$ and $i\sqrt k Y$, a common angular-speed cap $U$ and unobserved depolarization rate $\lambda$. The intermediate connection can preserve the field or destructively measure it and return a bounded classical drive.

[The proof](proof.md) gives the exact coherent optimum, finite-time two-sided bounds on the measured optimum and the sharp gap through cubic order in time. A passive phase attains the coherent value. Counting with adaptive detector displacements and a finite start realizes the measured lower polarization bound in the limit. For $k=1,\lambda=1,U=2,T=0.1$ the minimum measured entropy exceeds the coherent minimum by between 0.046834 and 0.049138 nats.

In the physical input-output dilation the Fubini-Study lengths diverge, so the direct Hamiltonian shortest-path explanation does not extend to that metric.

Proposed full answer to the requested bounds and geometric test for these resources. The bounds do not give the exact measurement value at every horizon. The reference power is finite for each policy with no common cap. The plant drive always has a common finite cap.

[Internal review](review.md) · [research record](log.md) · [selected technical events](trace.jsonl) · [checksums](SHA256SUMS)

Run `python3 -I -B check.py` with the Python 3 standard library. [Checks](check.py) · [output](checks.txt). Independent review is pending.
