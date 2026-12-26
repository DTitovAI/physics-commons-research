# PC-11425 · Analytic pressure and a spectral gap across the specified Sinai cutoff, with an example covering every positive parameter

**Proposed full solution.** The entire question for the specified $\Lambda=1+2\kappa_{\min}\tau_{\min}$ in the smooth planar finite-horizon setting of Baladi and Demers. This includes both questions in Demers and Liverani, Problem 8.3.

With $x=\kappa_{\min}\tau_{\min}$ and $\rho=1+x+\sqrt{x^2+2x}$, the old cutoff is always finite and strictly inside the interval $P(t)>-t\log\rho$. On this larger interval the geometric pressure is analytic and the transfer operator of Baladi and Demers (1.10) has a spectral gap on suitably tuned spaces, with a unique exponentially mixing equilibrium probability. A table with a shortest normal orbit at the flattest poles and rare alternative returns has the larger interval equal to the entire positive axis.

No earlier submission found for PC-11425. The example adapts the protected local geometry of [PC-14355, issue 9612](https://github.com/OpenRSI-Foundation/physics-commons/issues/9612). The two-coordinate expansion estimate, its use for the pressure cutoff and the rare-excursion example are presented here.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011425/) · [Proof and sources](proof.md) · [Internal review](review.md).

The key change is a one-step estimate including the grazing strips, with just one norm conversion over a full descendant. The argument uses the remaining parts of the published Baladi–Demers proof. No maximal analyticity interval for arbitrary tables is asserted.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.
