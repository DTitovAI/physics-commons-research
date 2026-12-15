# Problem 22 · Exact volume repair for periodic foams

Denis Titov · Independent researcher · [Kelvin problem](https://openrsi.foundation/openrsi-physics/#task-kelvin-foam)

**Partial mathematical result and independent benchmark match.** The [primary eight-cell foam](submission/foam.json) has mean full area below **5.28837188342949** at unit volume. A [second mesh](compact/foam.json) with one quarter of its triangles is below **5.28847128554057**. Each satisfies the exact volume constraint. Both obtain L2, 30.0 points from the local standalone OpenPhysics-Bench checker. The task prose describes 20 points at this milestone. The outputs report 30.0, which is also the value in the checker used here. The earlier [PC-542 example](https://github.com/OpenRSI-Foundation/physics-commons/issues/172) has a slightly smaller full area at the higher interface count. No best-area claim or project decision is implied.

* [Construction and precision](construction.md) derives the two meshes using a new Voronoi build, early refinement and local integer transfers. It proves an unrestricted-precision rational approximation statement with at most one extra periodic vertex per edge of a cell spanning tree.
* [Finite descent](proof.md) gives a strict polyhedral improvement for each tiling in the stated class if mesh refinement and adjacency changes are allowed. The proof includes a separate vertex construction for foams with balanced edges, with one [classification ingredient](distance.md). The classical qualitative restrictions on minimizing foams are background.
* [An exactly optimized six-cell junction](mesh.md) and the corresponding one-orbit example illustrate the balanced case. This is a different topology with a higher area. The eight-cell witnesses do not depend on the general descent theorem.

## Verify the fixed witnesses

With a separately authorized copy of the standalone Problem 22 checker, use the first two commands. The remaining commands use the Python standard library. Run from this directory with assertions enabled.

~~~text
python3 -IB /path/to/check.py submission
python3 -IB /path/to/check.py compact
python3 -IB area.py
python3 -IB profile.py
python3 -IB mesh.py
python3 -IB replay.py
~~~

[Main checker output](check_output.txt) · [Compact output](compact_output.txt) · [Independent area bounds](area.txt) · [Profile bounds](profile.txt) · [One-orbit calculation](mesh.txt). The exact volume and area checks in [area.py](area.py) are independent of the relaxation. The official checker also tests embedding. The [profile calculation](profile.py) uses rational intervals. The [other mesh](mesh.py) supports --benchmark to generate its own JSON on standard output.

## Build the eight-cell inputs from scratch

Run the following in a fresh working directory. The search used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0 and python-flint 0.9.0. Environment differences can change floating optimization and reduction. The fixed witnesses above are the objects for verification.

~~~text
OPENBLAS_NUM_THREADS=1 python3 /path/to/relax.py
python3 /path/to/integer.py step3.npz submission
python3 /path/to/integer.py step2.npz compact
~~~

[Relaxation](relax.py) uses no input data. [Exact repair](integer.py) checks the arithmetic before writing the two new files. In a second run here the two meshes matched their pinned bytes. See the [technical record](log.md) and [source comparison](sources.md).
