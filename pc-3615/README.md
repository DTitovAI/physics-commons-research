# PC-3615 · A material trace sum rule and polarization-resolved scattered-power bounds for the conventional electromagnetic S matrix

For bounded nonmagnetic scatterers with local damped electric Lorentz oscillators of integrated strength tensor $M$, I obtain $\int_0^\infty \big(\|S-S_{\rm vac}\|_{\rm HS}^2+\operatorname{Tr}(I-S^*S)\big)\,d\omega/\omega^2=\operatorname{tr}(M)/(3c^3)$. A direction-resolved version bounds the scattered power of a prescribed coherent beam in terms of its polarization and aperture, as well as simultaneous inputs. The derivation uses a matched causal port and a weighted Maxwell resolvent bound to transfer the forward extinction rule to the physical exterior channels.

I claim the conventional S-matrix result for the stated constitutive class, with a transfer principle for other media admitting the forward rule. The plane-wave oscillator-strength sum rule is known. Only scattering plus absorption has the exact total in (2). Scattering alone is bounded above. Neither an all-material theorem from passivity alone nor an impedance formula is claimed. The finite tests use a truncated frequency range without a fitted tail.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer with NumPy. The script compares partial-wave and quadrature cutoffs and tests the aperture and simultaneous-input bounds. It uses the outgoing wave convention for exp(-i omega t). The sum rule is analytic, not a fitted extrapolation. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Fundamental limits in photonics and electromagnetics, Eqs. (164)–(169) and Open Question 10](https://arxiv.org/abs/2605.24738).
- [Han et al., Causality Sum Rules in Conventional Scattering Matrices](https://arxiv.org/abs/2608.10427).
- [Mie coefficient and logarithmic derivative conventions for the finite tests](https://miepython.readthedocs.io/en/latest/07_algorithm.html).
