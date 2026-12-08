# Problem 78 · Product-basis obstructions for AME(8,4)

If a pure state of eight four-level systems is maximally mixed on every group of four, its expansion in **every** local orthonormal product basis must have at least **512** nonzero coefficients. The earlier exclusion of minimal support rules out exactly 256. The [proof](proof.md) also excludes 513. At 512 it forces equal magnitudes, minimum Hamming distance four and a balance law for the six unused distance-eight partners of each word. Whether 512 is attainable and whether any such state exists remain open.

A robust version applies even to approximate states. With at most 511 terms, some four-site marginal has trace distance at least **1/1792** from the maximally mixed state. Section 7 gives the extension to a small probability tail.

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
