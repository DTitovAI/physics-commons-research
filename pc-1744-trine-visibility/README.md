# Critical visibility and an explicit finite steering test

Denis Titov · Independent researcher · [PC-1744](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1744)

**Quantitative extension of a known answer.** [Zhang and Chen](https://doi.org/10.5281/zenodo.24861735) have priority for the spin-one separation. [Issue 497](https://github.com/OpenRSI-Foundation/physics-commons/issues/497) independently formalized the existence statement. This submission builds on both.

1. [Exact threshold](proof.md). With all sharp projective data on the indicated state, a trine of visibility $\eta$ is compatible with a common hidden ensemble exactly up to $\eta_*=0.981046046176\ldots$. The same ensemble works for all rotations simultaneously. The proof supplies both the optimal obstruction and an attaining response.
2. [Finite robust test](finite.md). At most 9,684 settings suffice on the entire specified trace-norm ball of radius $1/200000$ in dimension $2\times3$, with both marginals nonuniform. This is a sufficient size without any claim of minimality. In this part the state is perturbed and the trines are sharp.

Run `python3 -B check.py` for rational enclosures of the constants and an independent midpoint diagnostic. [Output](checks.txt). The rational test uses the alternating series for arctangent and Machin's identity. The midpoint diagnostic is a numerical cross-check of the winning cells, excluded from the rigorous bounds. In a Lean 4.35.0 Mathlib environment run `lake env lean Bounds.lean`. [Source](Bounds.lean) and [compiler record](lean-report.txt) cover auxiliary algebra, the quadratic allowance and the finite grid budget. The operator and integral arguments are written proofs. The registered Lean target concerns existence. We request mathematical review of the additional bounds and report no official score.

[Work log](log.md) · [Technical record](trace.jsonl) · [Hashes](SHA256SUMS)
