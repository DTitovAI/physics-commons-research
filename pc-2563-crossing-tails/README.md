# PC-2563 · A two-gap entropy production bound from signed crossings and exact one-cut recovery on a driven ring

**Proposed full solution.** The requested lower bound for a stated observation geometry. Two unequal gaps on a tagged ring suffice, even with hidden interacting coordinates. A single signed cut suffices for exact recovery on a single ring.

Use unit masses and unit circumferences, positive unknown drag and temperature in each coordinate, independent thermal noises and arbitrary smooth position forces on a torus in a smooth positive stationary law. Let $j$ be the difference of positive and negative crossing rates at one cut from the row sums of the pair frequencies. Write $H_{\ell,+}(s)$ for the frequency per unit observation time of consecutive positive hits across gap $\ell$ with duration at most $\ell/s$. For the two different arc lengths $\ell_1,\ell_2$,

$$
 \Sigma\ \ge\ j^2\lim_{s\to\infty}
 \frac{6\log(H_{\ell_1,+}(s)/H_{\ell_2,+}(s))}{(\ell_2-\ell_1)s}.
$$

The limit equals the tagged drag divided by temperature. Comparing equal speeds cancels an unknown tilt of the stationary velocity law. A short preparation interval controls position bias at high velocities. Counting actual hits in time windows keeps the odd-velocity flux. The bound is sharp at constant drive. For one particle and any smooth periodic position force, the two directional tails at a single cut recover the full steady rate exactly.

The bound uses ideal stationary frequencies down to arbitrarily short durations. Finite records can severely undersample these events. The formula does not assume a Markov chain of crossings or use a forward/reverse sum of pair log ratios as the rate. It allows a zero lower bound when dissipation occurs only in hidden variables.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script evaluates the free bridge variance and a separate constant-force flux formula with a bound on the correction for trajectories that turn. It checks both gap orderings, multiple temperatures and drags and all three drift signs. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2563](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2563) · [Fritz and Seifert](https://arxiv.org/abs/2603.05170) · [Entropic bounds on currents](https://arxiv.org/abs/1803.09447) · [Underdamped current precision, Eq. (8)](https://arxiv.org/abs/2202.10696)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes selected original Codex tool calls and their outputs for the initial proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. Omissions within extracts are marked.
