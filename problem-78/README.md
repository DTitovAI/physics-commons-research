# Problem 78 · Hamming distance, equal moduli and phase restrictions at support 512, and a trace-distance bound for short supports

At support 512, a hypothetical AME(8,4) state must have equal nonzero coefficient moduli and Hamming distance at least four in that product basis. Its phases obey a rectangle sign constraint on every balanced cut. The 35 opposite corners associated with each word are distinct, and its six remaining distance-eight partners satisfy a symbol balance law. Every normalized state on at most 511 product-basis strings has a four-site marginal at trace distance at least **1/1792** from the maximally mixed state.

The support threshold of 512 is an application of the classical four-wise independence bound of [Berend, Ernst, Kontorovich and Kumar, Theorem 2.5](https://arxiv.org/html/2407.18688v1). Their exact maximum match probability is 7/2560 for eight indicators with marginal probability 1/4. Each four-site bin must carry mass 1/256 and so contains at least two nonzero coefficients. Across a balanced cut, [Beasley, Brualdi and Shader, Theorem 2.2 of *Combinatorial Orthogonality*](https://link.springer.com/chapter/10.1007/978-1-4613-8354-3_11) then gives the two-by-two support blocks at 512 and excludes 513. The existence of the state and attainability at 512 remain open. The [proof](proof.md) includes a bound for distributions with a small tail outside 511 strings.

## What to check

The argument bounds individual product overlaps using four-site moments. The extremal case uses two-by-two unitary blocks, counting with integer coefficients, and consistency of complex phases across cuts. The [coefficients](dual.json) and both independent implementations of the finite checks are included. The analytic steps still need review. Run with Python 3.9 or later, with assertions enabled, from this folder.

~~~sh
python3 -I verify.py
python3 -I crosscheck.py
shasum -a 256 -c SHA256SUMS
~~~

The first script uses exact moment identities and verifies the certificate inequalities. The second enumerates the four-letter words directly and checks the same signed bounds without the block moment formula. See [first output](verification.txt), [enumeration output](crosscheck.txt), [work log](log.md) and [selected commands](trace/).

This partial result requests mathematical review. No state passing all 35 cuts, no general nonexistence proof, and no benchmark score are claimed. The Frontier program was not run. No gated task content is included. A separate PC-860 study uses a related probability argument and constructs a sharp **six-site encoding**. Here the count concerns **one eight-site state**. The equality and gap obstructions in this package do not follow from that construction.

## Sources

- [OpenRSI Physics, Problem 78](https://openrsi.foundation/openrsi-physics/#task-frontier-ame-8-4) and the [related formulation PC-859](https://openrsi.foundation/openrsi-physics/#commons/p/PC-859). Only the public problem statements were used. This work is submitted for consideration under Problem 78 alone.
- [Bernal](https://arxiv.org/abs/1807.00218) and the [eight-ququart problem survey](https://qiqc-op.com/problem/op_b08ad9d4371ed0cb/) for the obstruction to minimal support. [Ball, Moreno and Simoens](https://arxiv.org/abs/2401.06618) for the separate stabilizer obstruction.
- [Peled, Yadin and Yehudayoff](https://arxiv.org/abs/0801.0059) for the bounded-independence moment method. [Minimal decomposition entropy](https://arxiv.org/abs/2512.02749) for the product-basis perspective.
- [PC-860](https://openrsi.foundation/openrsi-physics/#commons/p/PC-860) and [our earlier six-site work](https://github.com/OpenRSI-Foundation/physics-commons/issues/249) for the related code problem.

Denis Titov · Independent researcher · AI-assisted research using OpenAI Codex (GPT-6). Code under the [repository license](../LICENSE-APACHE-2.0.txt).
