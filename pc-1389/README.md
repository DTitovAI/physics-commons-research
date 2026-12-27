# Three intervals for thermal qubit transfer

[PC-1389](https://openrsi.foundation/openrsi-physics/commons/p/PC-001389/) · Denis Titov · Independent researcher

**Proposed full solution for the two-rate thermal generator.** Fix the time, the two nonzero thermal jump rates, the common bare gap and a bound on the real signed exchange. The receiver starts in the ground state and is kept at the output. Fidelity is the Bell overlap in the laboratory frame. Heat and joint entropy production use the mixed sender. No additional dephasing or shape constraints are assumed.

At every reachable fidelity, a minimum is attained by one of six amplitude triples. Use alternating signs at the bound, or two signed pulses at the bound separated by a pause. Zero durations are allowed. Equations (1)–(4) of the [proof](proof.md) test feasibility, give the sharp cost, and recover a protocol using two durations. Section 6 reduces the level equation to degree at most four at each value of one sweep parameter. The remaining scalar roots can be transcendental.

Three intervals can be necessary. With time and exchange bound one, upward and downward rates one and three, bare gap $3\pi/2$ and fidelity $7/20$, the unique optimum up to null sets starts with negative exchange, pauses, then ends with positive exchange. Its entropy production in units of $k_B$ lies between 0.308135216 and 0.308135218.

[Qian #6589](https://github.com/OpenRSI-Foundation/physics-commons/issues/6589) supplied the trace-offset cost and convergence of a discretization. Here an identity closes the coherence equations in a single matrix. A second-order perturbation of three consecutive switches excludes them from the reachable boundary. Section 8 gives the [pinned earlier proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e392ba1892808afc52181dd31f1200a785295524/problems/PC-001389-result/proof.md) comparison and links to the thermodynamic and control literature.

## Reproduce the checks

From this directory, use Python 3.9 or newer with its standard library and assertions enabled.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the combined output with [checks.txt](checks.txt). The first program certifies the example using outward integer bounds. The second checks the switching calculation over the rationals and compares the reduced dynamics with direct laboratory-frame evolution. The general theorem is analytic. The problem is marked for expert verification.

[Internal review](review.md) · [Work log](log.md) · [Selected technical events](trace.jsonl) · [File digests](SHA256SUMS)

Text and data CC BY 4.0. Code Apache-2.0.
