# Cubic fermion encoding — optimal weight and a unit-cell lower bound

Denis Titov (DTitovAI), 6 December 2026. AI-assisted **partial result** for [Problem 4](https://openrsi.foundation/openrsi-physics/#task-fermion-encoding-lattice-v2).

The [proof](proof.md) rules out physical weight at most **three** on every infinite connected simple triangle-free six-regular graph under the specified Pauli algebra. On a periodic lattice in dimension $d$ it also proves **$Q\ge M+d-1$** for $M$ modes and $Q$ qubits per cell, without a weight assumption. The two arguments use local anticommutation and the quadratic term of the translation pairing, respectively.

Our [cubic example](submission/encoding.json) has weight **four** and four qubits for two modes. This jointly attains both bounds at $M=2$. The [official output](check_output.txt) is valid, level A, milestone L3, ratio 2, score 65.0. The unmodified checker scores this example only. The two impossibility proofs require mathematical review. The target $Q/M\le 3/2$ at weight four remains open for larger cells. No L4 is claimed.

## Reproduction

Use a C++17 compiler and CPython with assertions enabled. Run from this folder.

```sh
c++ -O3 -std=c++17 search.cpp -o /tmp/cubic-search
/tmp/cubic-search 2 2 0 4 75 > /tmp/cubic-candidates
python3 -I build.py 2 2 1 < /tmp/cubic-candidates > /tmp/cubic-example.json
cmp /tmp/cubic-example.json submission/encoding.json
python3 -I local_check.py
```

The search uses two data and two auxiliary orbits, no spectator Z entries for this run, maximum weight four, and a 75-candidate cap. It finds eight raw candidates. The second (zero-based index 1) gives the chosen file. The builder derives stabilizers from signed plaquettes. There is no claim that the search is exhaustive over all encodings.

The independent Python enumeration [output](local_result.json) checks the star obstructions. For a central weight two it selects one representative touching each distinct exterior site, and can find at most four. For a central weight three it selects one parity pair per distinct external vertex site, after the weight-two exclusion. All inter-pair restrictions must anticommute. The enumeration even bounds this by two pairs. It also classifies the possible single-axis endpoint groups. The main proof needs no code.

For the organizer test obtain the unmodified [OpenPhysics-Bench package at 7faa330](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/7faa3308f9ff0275edb20a3242dcadb7f5e668bb/tasks/fermion-encoding-lattice-v2) under its terms. With `CHECK` set to the absolute path to its `tests/check.py`, run

```sh
python3 -I "$CHECK" "$PWD/submission"
```

The verifier SHA-256 is `24353fe651ec7e026264adc8430a393ef9298a4cef3b595feb617a4ff3f41670`. The encoding SHA-256 is `10439abca978f2fbca522f1f3dc981701535d06c3339731b8d1627a10f086d17`. The verdict includes its own elapsed time and records version. No benchmark files are redistributed here.

## Sources and priority

- [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0003137) and [Setia et al.](https://arxiv.org/abs/1810.05274) give background on graph encodings. [Derby and Klassen](https://arxiv.org/abs/2101.10735) give compact encodings on several lattices. [Wei et al.](https://arxiv.org/abs/2509.00147) study high-distance encodings in two and three dimensions. The proofs here derive the bounds from the commutation and physical-weight requirements directly.
- The public problem listing and [issue 53](https://github.com/OpenRSI-Foundation/physics-commons/issues/53) already describe Astra's two-mode ratio-two example and its verification. This post-freeze report was visible before the work and is disclosed for comparison only. No novelty or independent priority is claimed for these numerical parameters or for the particular family of upper examples. No solution archive, author encoding data or construction code was obtained. Neither the proof nor the witness generator uses such files. The search is generated from the commutation constraints. The proof of impossibility uses no post-cutoff mathematical result.
- The program returns a raw score of 65.0 for this input. We reproduce its return value verbatim and make no inference about any external points conversion.

[Work log](log.md) · [Redacted execution record](trajectory.jsonl). The text and data are CC BY 4.0. The original C++ and Python code is Apache-2.0 under the repository license.
