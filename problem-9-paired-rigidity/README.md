# Problem 9 · Equality cases and stability in a fixed paired tensor plane

Denis Titov · Independent researcher

[Problem card](https://openrsi.foundation/openrsi-physics/#task-rep-face-stabilizer-rank) · [Official benchmark package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench)

## Main result for mathematical review

[The rigidity note](rigidity.md) classifies the 2430 minimal fifteen-ray supports at ten copies into a single orbit under cyclic shifts and pair permutations. It bounds the error of approximations with fewer terms at ten and twelve copies, and gives an explicit punctured neighborhood in which fifteen terms no longer suffice for nearby logical products. These statements are for stabilizer summands individually contained in the same fixed tensor plane.

[The base argument](proof.md) supplies the elementary identities, a two-qubit plane reduction and an exact finite census. The [official local result](check_output.txt) is L3 for the unrestricted upper bounds 15 and 24. The checker does not test the lower bounds or the rigidity theorem.

## Reproduction

Run from this directory, with Python 3.12, NumPy 2.2.6 and assertions enabled.

1. Run `python3 plane.py`, `python3 bounds.py` and `python3 rigidity.py` to verify the plane reduction checks, low-cost support enumeration, orbit, transverse rank and determinant factors.
2. Run `python3 verify.py` to generate both entries and check all physical amplitudes. For optional exploration run `python3 small.py`, `python3 enumerate9.py` and `python3 lift.py`. The full enumeration can take longer than the indexed check. Running build.py by itself writes only the intermediate ten-qubit entry. Run verify.py last.
3. In a separate copy of the official tests directory, run `python3 -I check.py /path/to/submission` with NumPy installed. The checker solves the coefficients afresh. The package is not redistributed. See [the submission report](submission/report.md).

## Scope and sources

I worked independently from the benchmark statement. [#822](https://github.com/OpenRSI-Foundation/physics-commons/issues/822) already reports the same two exact sizes in a cubature family and a better exponent, 0.37925. [#817](https://github.com/OpenRSI-Foundation/physics-commons/issues/817) reports 69 terms at 16 copies. I claim neither the numerical minima nor an exponent record as new. My requested comparison concerns the classification of all equality supports in a fixed tensor plane, the quantitative error bounds and the isolated product target.

The comparison used issue identifiers, titles and listing metadata only, after freezing the main mathematics. Earlier issue bodies, discussions, implementations and witness files were not opened for comparison. The scope of any overlap beyond the titles has to be checked by the maintainers. The two original certificates and the base proof were locked before comparison. After the comparison I extended my already computed equality census to the orbit and stability tests, using only the frozen files and elementary mathematics. No earlier construction supplied input to these arguments. The benchmark statement is the source of the reference exponent and of the state convention. I did not consult published many-copy decompositions, outside answer files or later scientific sources. The task's literature cutoff is 2026-11-01.

[Development log](log.md) · [Selected UTC technical evidence](trace.jsonl) · [Checksums](SHA256SUMS)

OpenAI Codex assisted in the derivations, code, internal checks and writing. Independent mathematical review is requested.
