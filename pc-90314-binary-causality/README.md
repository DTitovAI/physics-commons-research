# PC-90314 · A sharp noise bound attainable with extensible causality

The negative answer to [PC-90314](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90314) already appears in [Turturean and Bao](https://github.com/physical-superintelligence/oqp-batch-2026/tree/e5dd29ca987a15c883f3a19a97372acf155b617c/oqp43-extensible-causality). This submission offers a quantitative strengthening.

With two binary outputs diagonal in local bases, the amount of the process's own output average needed to restore causal separability is at most $\sqrt2-1$ per unit of process. We prove equality for a four-qubit example with uniform background, hence ordinary white noise, that remains causal in every experiment with arbitrary shared entangled auxiliary inputs. At one rational interior point the required ratio is exactly $1/5$, while $3/20$ already suffices for the prior work's Eq. (9). Those last two comparisons use the same ordinary white noise.

## Files and reproduction

1. Read [the written argument](proof.md) and [the literature comparison and internal review](review.md).
2. From this directory run `python3 -I check.py` with Python 3.9 or later, standard library only, assertions enabled. Compare [the output](checks.txt). Computations are checks of finite instances.
3. In a compatible Mathlib project with Lean 4.35.0, put [Bounds.lean](Bounds.lean) in the working directory and run `lake env lean Bounds.lean`. The [report](lean-report.txt) covers the stated arithmetic lemmas only.
4. Check the other nine files with `shasum -a 256 -c SHA256SUMS`. [Work log](log.md) and [selected technical events](trace.jsonl) give the development record.

OpenAI Codex assisted with research, derivation, drafting, implementation and internal checks. The full written argument is submitted for independent verification.
