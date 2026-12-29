# PC-5923 · A tail law and a heating budget for an open magnetized slab

Independent research with OpenAI Codex. Contributor details are in the submission.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5923) · [Proof](proof.md) · [Tests](tests.md) · [Scope and internal review](review.md) · [Prior work](sources.md)

**Partial result for a solvable driven model.** The stability condition (5) forces $r/\sqrt{\kappa}>2\sqrt{10}$. The self-field drain is small in the stationary power balance in this regime. Section 6.2 corrects the sign in (19) and proves strict positivity by convexity and work balance. [Algebra controls](entropy.py) run with Python 3.11 or later. Finite longitudinal electric pulses act in a magnetized slab with self-consistent charge, elastic deflection and separate, continuous thermal replacement. The drive is external. Escape is essential. Condition (5) quantifies the required stability. Driven kinetic turbulence here is longitudinal, with no turbulent magnetic cascade or closed-system limit.

The speed tail costs $(R/A)[\beta\log R+(\beta+1)\log\log R/2+H_*-\beta+o(1)]$ on the negative log scale. Equation (12) specifies the constant from escape, scattering and the packet law. The main steps are a potential-work bound valid across rotations, a marked one-step estimate including ordinary periods, and two different angular comparisons for the two sides of the tail. Equations (8)–(10) give finite-history predictions and a bulk comparison. Equations (15)–(20) separate stirring, charge response, velocity flux and irreversible exchange. In this model a positive heating rate survives at zero elastic scattering. Fine collisional production tends to zero.

## Reproduce

From this directory, use Python 3.9 or later, a C++17 compiler and optionally a modern JavaScript runtime. No Python dependencies. No machine checker is provided for this task.

~~~sh
python3 -IB check.py
python3 -IB stress.py
python3 -IB tail.py
c++ -std=c++17 -ffp-contract=off -O3 plasma.cpp -o plasma
./plasma
node replay.js
~~~

Compare to [bounds](check_output.txt), [field and pulse controls](stress_output.txt), [tilted integrals](tail_output.txt) and [particle results](plasma_output.txt). The optional JavaScript port writes the particle rows without a header. The same sampling scheme is used in both languages. Floating-point last digits can differ. Use the mathematical estimates for the continuum conclusions. The simulation tests accessible observables, with a paired diagnostic for the small self-field contribution and no direct sampling of asymptotic tails.

[Log](log.md) · [Selected timed technical events](trace.jsonl) · [Hashes](SHA256SUMS). The event file includes intermediate attempts and outputs superseded by the final files. The log identifies corrections to the transform test and the normalization of the field. Original text and data under CC BY 4.0. Original code under Apache-2.0.
