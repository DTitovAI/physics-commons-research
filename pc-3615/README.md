# PC-3615 · A material trace sum rule and polarization-resolved scattered-power bounds for the conventional electromagnetic S matrix

For bounded nonmagnetic scatterers with local damped electric Lorentz oscillators of integrated strength tensor $M$, I obtain $\int_0^\infty \big(\|S-S_{\rm vac}\|_{\rm HS}^2+\operatorname{Tr}(I-S^*S)\big)\,d\omega/\omega^2=\operatorname{tr}(M)/(3c^3)$. A direction-resolved version bounds the scattered power of a prescribed coherent beam in terms of its polarization and aperture, as well as simultaneous inputs. The derivation uses a matched causal port and a weighted Maxwell resolvent bound to transfer the forward extinction rule to the physical exterior channels.

In locally isotropic media the uniform trace (2) follows from the Waterman orientation average and the scalar extinction f-sum. Section 4.1 gives the normalization and references. The tensor forward argument (7) for local Lorentz oscillators retains the directional coefficient needed for real angular and polarization weights (3). Equation (4) bounds a fixed coherent beam including interference between directions. For transfer to other media, Section 4.3 requires a measurable square-integrable Gram factor with the physical plane-wave diagonal, together with the forward rule. No independent novelty is claimed for the locally isotropic trace. No general impedance result is asserted.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer with NumPy. The script compares partial-wave and quadrature cutoffs and tests the aperture and simultaneous-input bounds. It uses the outgoing wave convention for exp(-i omega t). The sum rule is analytic, not a fitted extrapolation. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Fundamental limits in photonics and electromagnetics, Eqs. (164)–(169) and Open Question 10](https://arxiv.org/abs/2605.24738).
- [Han et al., Causality Sum Rules in Conventional Scattering Matrices](https://arxiv.org/abs/2608.10427).
- [Mie coefficient and logarithmic derivative conventions for the finite tests](https://miepython.readthedocs.io/en/latest/07_algorithm.html).
- [Mishchenko, Travis and Lacis, Scattering, Absorption, and Emission of Light by Small Particles, Chapter 5, Eqs. (5.45) and (5.102)](https://www.giss.nasa.gov/pubs/books/2002_Mishchenko_mi06300n/book2_part_ii.pdf).
- [Yang et al., Ultimate Limit of Light Extinction by Nanophotonic Structures, Eq. (1), DOI 10.1021/acs.nanolett.5b03512](https://www.nanophotonics.org/assets/pdfs/paper267.pdf).
