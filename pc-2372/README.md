# PC-2372 · Exact adaptive LOCC depth and an unbounded hierarchy for pure-state conversions on five parties

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372) · [Proof](proof.md) · Proposed partial result

For full-local-rank pure-state pairs whose complete normalized product-effect tuples admit the specified finite abelian character representation, I prove that the minimum sequential LOCC depth is a shortest path on closed character sets, with no path meaning no finite protocol. For five parties of local dimension $d=p^m$ with $p$ an odd prime, I construct a pure input and a single pure target with exact minimum $m+1$ one-party broadcast steps, including adaptive protocols. A separate five-level example admits a deterministic separable channel and a possible final local measurement, yet a proper subset of coordinates blocks finite LOCC from this input.

The number of parties stays fixed while local dimension grows. Each step allows one sender with arbitrary outcome alphabet and free final local corrections. The proof determines the full projective product stabilizer for the chosen five-cycle, including the non-Pauli inversion. The two directions use conditional means of normalized local effects and a constructive coset protocol. This leaves arbitrary orbits and rank-decreasing pairs open. The exact enumeration covers ten instances, and a separate numerical replay tests all 90 corrected branches at dimensions 3 and 9. The optimality argument for general instruments needs mathematical review. Our [PC-861 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/208) concerns bipartite mixed states.

## Reproduction

Run **python3 -I verify.py** from this directory with assertions enabled. The main calculation uses only the standard library and was tested with Python 3.12.14. The program tests closed sets, depth, coset partitions, signed frequencies and small Pauli stabilizer groups. The optional [dense replay](simulate.py) uses NumPy 2.3.5 and can be run with **python3 -I simulate.py**. It checks both the local instruments and every corrected branch at dimensions 3 and 9. See [output](verification.txt), [research log](log.md) and [replay](trace/README.md). The catalogue specifies expert review and provides no official checking program.

## Sources consulted

- [Nielsen, bipartite criterion](https://arxiv.org/abs/quant-ph/9811053) and [Sauerwein et al., generic multipartite states](https://arxiv.org/abs/1711.11056).
- [Spee et al.](https://arxiv.org/abs/1606.04418) and [de Vicente et al.](https://arxiv.org/abs/1607.05145) on finite-round conversions, [Hebenstreit et al. on null outcomes](https://arxiv.org/abs/1911.00004).
- [Englbrecht and Kraus, stabilizer symmetries](https://arxiv.org/abs/2001.07106) and [Li et al., families of states](https://arxiv.org/abs/2302.03139).
- [Chitambar](https://arxiv.org/abs/1105.3451) and [Chitambar and Hsieh](https://arxiv.org/abs/1610.01998) on communication-round complexity.

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, proof development, drafting and verification. Python for exact integer tests and NumPy for a separate dense complex-matrix replay.
