# Reproducing the antipodal-pair theorem and the energy interval

For ten unit charges with Coulomb repulsion the bicapped square antiprism is the unique minimizer whenever a pair is antipodal. An explicit tolerance also applies to a global minimizer with a nearly antipodal pair. The registered program gives an unrestricted energy lower bound of 32.71588. [Proof and exact scope](proof.md) · [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/620)

## Mathematical certificate

Use Python 3.9 or later with NumPy, in this folder. Run without Python's optimization flag so that assertions are enabled. The C++ replay uses a C++17 compiler with signed 128-bit integer support, such as Clang or GCC.

    python3 -B bernstein_input.py initial-coefficients.txt
    c++ -O3 -std=c++17 subdivide.cpp -o subdivide
    ./subdivide initial-coefficients.txt
    python3 -B replay_boxes.py initial-coefficients.txt
    python3 -B audit.py
    python3 -B slice_basin.py
    python3 -B tilt_bound.py ./subdivide --python-replay
    python3 -B tilt_response.py
    python3 -B rings.py
    python3 -B latitude_counts.py

Both subdivision programs certify 1,072 terminal boxes to maximum depth 99. They share the initial rational polynomial encoder and use separate implementations of subdivision. The audit also evaluates the polynomial directly at eight specified rational triples. The Hessian calculation gives a radius of \(1/3000\) in the rotation-balanced slice and a lower bound of \(I/100\) there. The tilt calculation verifies four additional rectangles and the positive energy cost in the remaining part of \(|a+b|\le1/10000\). The scalar calculation and unequal-population check use the Python standard library. The [axial](axial-kernel.json) and [tilted](tilted-kernel.json) coefficient files contain the rational witnesses. Numerical optimization is unnecessary to verify them. [Verification record](trace.jsonl)

## Registered energy certificate

Use an authorized copy of the unmodified Problem 28 checking program, its documented dependencies, and [the submission folder](submission/proof.json). For example, from this directory with the project checker installed alongside it, run the following command.

    python3 /path/to/problem/check.py submission

The reported local verdict is L1 and 17.121742 points across the two problem sizes. For ten charges the energy interval is [32.71588, 32.71694946014759] at the displayed precision. For nine it is [25.757499999996, 25.759986531269835]. The output includes per-piece exclusions, energy bounds and two-parameter coverage. Sections 1–5 of the paper are verified separately by the mathematical certificate above. [Official local output](check_output.txt) · [Provenance and comparison](log.md)
