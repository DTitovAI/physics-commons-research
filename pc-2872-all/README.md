# PC-2872 · Direct orbits for every mass ratio in the lighter component

Denis Titov, independent researcher, with OpenAI Codex.

**Proposed full solution of the [written existence question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002872/).** For $0<\mu\le1/2$, $E<E_1(\mu)$, a collision-free orbit makes a simple positive turn about the lighter primary. This includes the full mass range for the system in the question. The model is planar and circular. This is not a claim about constructing global surfaces of section, the observed physical trajectory of a satellite, or stability.

[Proof and references](proof.md) · [Earlier small-mass result #11505](https://github.com/OpenRSI-Foundation/physics-commons/issues/11505) · [Internal review](review.md)

The old sufficient bound was $8\cdot10^{-6}$. One angular calculation now handles the compactified low-energy end for all mass ratios. Near the saddle we change to regularized flight time, checking the radial speed at the actual opposite-ray crossing. The sign bracket can move to much smaller initial radii.

## Reproduce in this directory

Use C++20 with signed 128-bit integers, for example Clang. The first two programs together constitute one proof run. The second pair repeats it at increased precision and order.

~~~sh
clang++ -std=c++20 -O3 angular.cpp -o angular
./angular
clang++ -std=c++20 -O3 flight.cpp -o flight
./flight
clang++ -std=c++20 -O3 -DREFINED angular.cpp -o angular-fine
./angular-fine
clang++ -std=c++20 -O3 -DREFINED flight.cpp -o flight-fine
./flight-fine
~~~

Compare to [checks.txt](checks.txt). The signed and domain totals must all pass. Flight row 4 is excluded by a proved energy inequality. For a different dynamical formulation of the flight check and a separate nonrigorous diagnostic use

~~~sh
clang++ -std=c++20 -O3 velocity.cpp -o velocity
./velocity
python3 -IB cartesian.py
~~~

See [velocity results](velocity.txt) and [Cartesian results](diagnostic.txt). Floating last digits may vary. All checks are internal. The project lists expert verification. No external review of this extension is claimed.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [Checksums](SHA256SUMS). Original text and data under CC BY 4.0, original code under Apache-2.0.

An additional [rational diagnostic](identities.py) compares the saddle derivative and the two regularized acceleration formulas. Run `python3 -IB identities.py` for the [output](identities.txt). This finite algebra check is supplementary.
