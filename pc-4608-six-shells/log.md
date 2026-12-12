# Work log · 12 December 2026

* Read the specified lattice forcing and damping law and compared the two stationary balances with the underlying literature. Kept the exact normalized lattice centroid throughout.
* For missing short increments, subtracted the constant part of the Fourier kernels and solved a finite linear system on the damped modes. Checked the boundary term separately. Used a localized perturbation preserving the two totals to test the best possible order under relaxation.
* Separated the two groups of damped modes on opposite sides of the injection centroid. Chose the shift by equalizing the coefficients at squared lengths 4 and 5. Derived the vanishing criterion and the optimal interval with relative low powers.
* Developed the finite-record variant with its endpoint terms and the direct stochastic lower bound. Neither uses a mixing rate.
* Bounded the Gaussian tails and the threshold constants with rational arithmetic. Tested synthetic spectra, the equality case and disk integration with a jump. Checked five auxiliary statements locally in Lean. No numerical extrapolation from a turbulent simulation was used.

The linked trajectory is a redacted selection of local verification calls. This is a proposed partial result for expert review.
