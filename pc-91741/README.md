# PC-91741 · Anonymous synchronous bit protection on the icosahedron, part (b)

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

One finite-state rule uses only the old state, the multiset of neighbor states and fresh private bits. With $p_0=2^{-131072}$ and $c=1/100$, each fixed vertex reads the wrong bit with probability below $1/4$ for either uniform start, every subdivision size $n$, $0\le p\le p_0$ and every integer time $t\le \exp(cn)$. Faults may overwrite all fields. A six-sheeted cover supplies witnesses for wrong directed messages. No independence of the fault set from the private coins is needed.

The guaranteed threshold is tiny and the state space is very large. This is an existence claim per site and time. Neither the threshold nor the alphabet size is optimized.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The finite checks cover 49,920 local patterns with record permutations, 30 tip cases and 68,556 unmarked updates under test faults and collisions on six mesh sizes. Marked events are unconstrained. The numerical constants are checked with rational arithmetic. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-91741 · One bit on a triangulated sphere](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91741) · [Abylkairov, fixed proof](https://github.com/sultan11th/physics-commons-research/blob/34ea2d3fe65609dd5cf62dc00b5c69e83804d040/pc-91741/proof.md) · [Gács, A new version of Toom’s proof](https://arxiv.org/abs/2105.05968)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.
