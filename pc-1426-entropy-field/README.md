# PC-1426 · Entropy bounds for a coherent field link versus a pointwise-capped measured drive (partial result)

**Partial result for one asymmetric feedback budget.** The coherent connection transmits the noisy field itself. The measured circuit has a fresh vacuum at the second port and can act on the plant only through a drive with a fixed pointwise cap. The bounds depend on this restriction. A finite-length geometric explanation of their size remains open.

A maximally mixed qubit meets two fixed vacuum ports with couplings $\sqrt k Z$ and $i\sqrt k Y$, a common angular-speed cap $U$ and unobserved depolarization rate $\lambda$. The intermediate connection can preserve the field or destructively measure it and return a bounded classical drive.

[The proof](proof.md) gives the exact coherent optimum, finite-time two-sided bounds on the measured optimum and the sharp gap through cubic order in time. A passive phase attains the coherent value. Counting with adaptive detector displacements and a finite start realizes the measured lower polarization bound in the limit. For $k=1,\lambda=1,U=2,T=0.1$ the minimum measured entropy exceeds the coherent minimum by between 0.046834 and 0.049138 nats.

[Schuture’s current-feedback example](https://github.com/OpenRSI-Foundation/physics-commons/issues/8999#issuecomment-8102870584) shows why the cap matters. With a rotation proportional to the instantaneous homodyne current, a drive excluded by the cap, the measured policy can even beat the coherent optimum in this model. Section 5 verifies the example.

The divergence of the Fubini–Study length follows from emission into fresh vacuum and does not quantify the gap. The measured optimum at arbitrary horizons and comparisons with different resource constraints remain open.

[Internal review](review.md) · [research record](log.md) · [selected technical events](trace.jsonl) · [checksums](SHA256SUMS)

Run `python3 -I -B check.py` with the Python 3 standard library. [Checks](check.py) · [output](checks.txt). Independent review is pending.
