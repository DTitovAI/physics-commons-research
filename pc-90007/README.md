# PC-90007 · Logarithmic purification and charge sharpening in the interacting Poisson-monitored fermion ring at high measurement rates

For the full mixed initial state and all Born outcomes, both hitting times are at most log(64 C L³)/a whenever γ > 27 h, with h = max(J, J/2 + |U|/4), a = (γ − 27 h)/2, x = 27 h/(γ − a) and C = 1 + 2x/(1 − x)². In particular for 0 < |U| ≤ 2J and γ > 27J, exponential purification time is excluded and both times are O(log L). The proposal gives O(L/γ) charge sharpening in general and the corresponding purification upper bound for U = 0.

This is a sufficient high-rate exclusion. The existence question at weak monitoring and the neighborhood of the origin remain open. The proof combines a projected two-copy Dyson series, exact resummation outside selected components, and a joint Poisson bound for disjoint tree segments. It treats the parity sign on the periodic bond explicitly. The factor 27 is a combinatorial bound, with no claim of a sharp transition rate.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer. The script checks 112 insertion patterns on four sites, all outcome strings for each schedule, Jordan–Wigner signs, ternary tree counts and threshold arithmetic. The Dyson resummation and the infinite-size estimate require reading the proof. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Kangqiao Liu's proposal #296](https://github.com/OpenRSI-Foundation/physics-commons/issues/296) for the model, thresholds and baseline.
- [Poboiko and Mirlin on free dynamics](https://arxiv.org/abs/2512.01772) and [Poboiko et al. on interacting fermions](https://arxiv.org/abs/2410.07334).
- [Measurement-induced phase transitions and spacetime connectivity](https://arxiv.org/abs/1808.05953) and [the rate of purification of quantum trajectories](https://arxiv.org/abs/2601.14023) for context.
