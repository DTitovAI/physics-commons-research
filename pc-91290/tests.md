# Reproduction of the finite inequalities

Run both commands from this directory with Python 3.9 or later. Allow several minutes on one core. Both scripts use only arbitrary-precision integer arithmetic, including integer square roots. No third-party packages or external files are read.

    python3 -IB check.py
    python3 -IB stress.py

[check.py](check.py) uses the grouped first inequality of §6 of the proof on the whole domain, $p_0=1/2$, $g=0.345$. Expected [output](check_output.txt) includes 5,259,934 excluded leaves.

[stress.py](stress.py) uses the direct expression for the same test on $p_0=27/50$, $g=0.333$. Expected [output](stress_output.txt) includes 2,724,375 excluded leaves. The second run proves the additional restricted statement. It shares the chord argument with the first.

The three coordinates covered are concurrence, ratio product and kernel concurrence. The scale is ten billion. Tests 1 and 2 exclude by the scalar determinant bound and marginal length respectively. Tests 3 and 4 exclude by one chord alone. Test 5 excludes by disjoint feasible intervals of the two chords. An unresolved box is never discarded on a width or iteration limit. The printed minimum half-width is a subdivision diagnostic, not an error estimate.

The scripts verify the reduced scalar problem. They do not establish the analytic reduction independently or test experimental data.
