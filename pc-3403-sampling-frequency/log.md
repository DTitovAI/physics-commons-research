# Research and verification log

On 11 December 2026 we compared the public task with Kangqiao Liu's earlier proof. The prior resonant qubit threshold and Lipschitz-dependent perturbation estimate are the starting points. Those results allow the general constants of the plant to enter the sampling estimate.

We added a coherent \(Z\) rotation, which drops out of the nominal mean-infidelity drift. Integration of the frozen command gives a transverse response of the opposite sign at \(3\pi/2\) radians per bin. We checked separately what this fact implies for a directly observed qubit and what requires a different observation. For the direct observation we used a many-step derivative estimate in expectation. The independent ancillary readout leaves a deterministic reduced dynamics and yields the stronger practical-stability obstruction.

We bounded the bin rotation directly by an integral inequality. For a known drift the rotating-frame control recovers the zero-detuning bound. Extremizing the exact one-step mean-infidelity ratio at fixed initial coherence leaves two pure input states; a one-variable supremum suffices for the entire ball.

The exact inequalities use upper and lower rational enclosures of \(\pi\). The numerical cross-check implements both Bloch-vector evolution and the density-matrix Lindblad equation using different algorithms. For 48 comparisons on 24 randomly chosen physical states the maximum componentwise discrepancy was below \(3\times10^{-10}\). The checked trajectory and the analytic parameter bounds are recorded in [verification.json](verification.json). The site provides expert assessment for this problem.
