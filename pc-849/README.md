# PC-849 · Periodic chains recover the entire boundary of the Feinberg–Zee spectrum, with a finite-period estimate

Let $P$ be the closure of the union of all periodic Bloch spectra and $\Sigma$ the almost-sure spectrum. I prove $\partial\Sigma\subseteq P$ and show that $\Sigma\setminus P$ is a union of whole bounded components of $\mathbb C\setminus P$, so the polynomial hulls agree. Equation (1) gives a finite-period distance estimate using a resolvent bound at a nearby exterior point.

This addresses the reverse inclusion at all boundary points in the original proposal [#198](https://github.com/OpenRSI-Foundation/physics-commons/issues/198). It leaves open whether a hole of $P$ can be filled by $\Sigma$. The proof bounds the normalized Floquet exponent on an adaptively chosen word and propagates small exponents by Harnack's inequality. The interior statement concerns small singular values, without inferring eigenvalues from them. No period-independent conditioning is assumed.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10 or newer and NumPy (tested with 2.3.5). The tests include periods one and two, 254 words of length up to seven, 126 bounded Bloch orbits, separate stress paths for both threshold alternatives, and the adjoint and localization identities. These finite tests do not settle the full conjecture. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Original proposal by Junqing Wang, issue #198](https://github.com/OpenRSI-Foundation/physics-commons/issues/198).
- [Chandler-Wilde and Hagger, periodic symmetries and the conjecture](https://arxiv.org/abs/1509.00791).
- [Hagger, finite tridiagonal sign eigenvalues and periodic spectra](https://arxiv.org/abs/1412.1724).
