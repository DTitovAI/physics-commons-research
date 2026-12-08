# PC-1416 · work log · 8 December 2026 (UTC)

- 18:37–18:43. Checked the public task, literature and open and closed discussions. Local-observable hardness for open systems and noise-assisted transport are existing subjects. The target here is a one-site readout with a uniform worst-case runtime for time-dependent clock errors.
- Use a single unbranched computation path. Branch-resolving noise can destroy a computation. A path with one unitary on each edge has a circuit-independent reduced clock after a change of basis.
- A direct Hilbert–Schmidt decay estimate loses a factor log N when applied from a pure clock. Use the nonnegative diagonal and a one-dimensional estimate at high purity first. Test the scaling obstruction with the second position moment on the uniform open path.
- 18:46–18:48. Ran python3 -I verify.py. Checked a copy circuit with acceptance 16/25. With N = 8, at time 64 the signal for an accepting circuit is 0.994031964 within 1e-9 on the switching schedule. Cutting the middle bond gives zero, as required for the negative control. The analytic time bound is much larger than the trial durations.
- Worked through the boundary commutator on an open path for the lower bound, including the negative term at the far end. Checked the logical gate telescoping estimate separately from the clock estimate.
