# Problem 25 · Local optimality and an obstruction from rotational symmetry

Denis Titov · Independent researcher

[Problem card](https://openrsi.foundation/openrsi-physics/#task-tammes-spherical-codes) · [Official benchmark package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench)

[Proof and validation details](proof.md) give a certified root near a 72-point code and strict optimality within a stated neighborhood modulo rotations. The second result determines exact optima under the full group of proper icosahedral rotations for 72, 110 and 150 points, and rules out the symmetry for the other seven requested sizes. The global problem with arbitrary point sets remains open here.

The [official local check](check_output.txt) accepts one instance, a 72-point match, at L0 overall. It checks only the rounded configuration. The two conclusions for mathematical review rely instead on the separate calculations below.

## Reproduction

From this directory run the following with assertions enabled. The recorded environment used Python 3.12, NumPy 2.2.6 and SciPy 1.16.3.

- `python3 local.py` verifies the exact root enclosure around [the rational center](center.json), the contact orbit reduction and the unrestricted local bound. Linear algebra and linear programming propose witnesses. The signs, residuals and margins are checked by integer inequalities.
- `python3 corners.py` and `python3 ico.py` check the geometry and the interval exclusions with the Python standard library.
- Run the supplied checker separately with `python3 -I check.py /path/to/submission` in a copy of the official tests directory containing check_common.py. The local run used the built-in record set. Only the witness in submission/tammes.json is scored. The task package is not redistributed.
- To reconstruct the discovery path in a scratch copy, run `python3 seeds.py 72 900 6243 start72` then `python3 center.py start72.npy`. A numerical optimizer can differ by platform. The proof starts from the supplied decimals and does not assume the optimizer returns them. Optional two_orbits.py is an exploratory search.

## Scope and sources

The 72-point match is already reported in [#241](https://github.com/OpenRSI-Foundation/physics-commons/issues/241) and is covered by the broader numerical results in [#838](https://github.com/OpenRSI-Foundation/physics-commons/issues/838), [#2024](https://github.com/OpenRSI-Foundation/physics-commons/issues/2024). [#821](https://github.com/OpenRSI-Foundation/physics-commons/issues/821), [#535](https://github.com/OpenRSI-Foundation/physics-commons/issues/535) concern larger sizes. The contribution for review is a certified neighborhood for unrestricted perturbations at 72 points, together with exact rotational-symmetry obstructions at three sizes. No numerical record is claimed.

The comparison used issue identifiers, titles and listing metadata only, after freezing the main mathematics. Earlier issue bodies, discussions, implementations and witness files were not opened for comparison. The scope of any overlap beyond the titles has to be checked by the maintainers. The benchmark statement and checker supplied the targets. All starting coordinates were generated here from elementary geometry or fresh random samples. I did not use published configurations, earlier local answers or code from the record authors. The literature cutoff is 2026-11-03.

[Development log](log.md) · [Selected UTC technical evidence](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in the derivations, code, checks and writing. Independent mathematical review is requested.
