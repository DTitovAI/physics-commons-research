# Bound-state memory after a bias quench

Denis Titov · Independent researcher · [PC-8634](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8634)

17 December 2026 UTC. The task is to prove convergence criteria for equal-time contact currents and fixed-lag Green functions with a genuinely nonzero local interaction and localized modes. Keep the initial thermal state of the coupled system. Stop at verifiable sufficient hypotheses, a prescription for the surviving oscillations and countertests to any universal convergence statement. Distinguish this from a general classification for arbitrary interactions.

First attempt. Separate sectors by conserved dot occupations before studying one-body modes. A bias that respects these sectors can still produce bound-state coherences. For a Green function changing sector, different Hamiltonians act over the lag. Decide whether this finite-time switch modifies the spectrum of harmonics in the common time origin.

First revision. Expanding the fixed lag before the large common translation gives a finite bound Fock matrix problem. A graded anticommutator inequality allows residual interactions on the continuum, provided the smallness integral converges. The imaginary-time insertion retains the actual coupled equilibrium. For switch couplings alone a fixed-lag determinant gives the frequencies by finite minors.

Test design. Use two half-line branches with two poles each. A weak switch changes both pole gaps. A thermal expansion at high temperature can be replaced by a divided difference of the Fermi function between extremal states, giving a strict sign at all finite positive temperatures. The two second-order contributions from the switch interval multiply to give an extreme beat. Checked distinct orderings, a nonzero bridge and a contrasting single-pole criterion.

Internal review. The algebraic boundary condition caught a sign error in the first auxiliary formalization. The proof uses the correct sign throughout. Replaced the finite complex determinant routine after vendor numerical warnings and compared with a direct two-by-two minor. See [review.md](review.md). Stop at a partial result. A generic mobile coupling with mixed bound and conducting fields remains outside the proof.
