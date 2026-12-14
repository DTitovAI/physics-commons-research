# Checks for a mathematical reader

The main questions are whether the estimates survive normalization and whether any argument presupposes control at infinity that it is meant to prove.

* **Two different mass functionals.** The dyadic potential with kernel min(1, R/|v|) and its smooth counterpart are comparable within a factor of the square root of two. The exterior group is defined by a weighted mass, so its ordinary mass could be infinite. In the rotation argument the vector from this group is used without normalizing by the mass of a faster-decaying test.
* **Density bound after rescaling.** A bound by one is used for the unscaled finite-mass proof. For the normalized estimate it may become arbitrarily large. It enters only the preliminary continuity and cutoff justifications. In particular the moment of the logarithm is controlled using a third centre, before applying the time argument.
* **Power count.** For a trial log-gradient weight with exponent $a$, the upper exponent in the annular estimate for $G$ is $1-a$, requiring $a>1$. For the mass variation the separated-pair factor is bounded by $d_{\min}^{2a-4}/d_{\max}$, requiring $a\le3/2$. The proof uses $a=3/2$. The larger cutoff used in the earlier logarithmic argument is unnecessary.
* **Time endpoints.** Only the second half of a short interval has the given dissipation integral bound independently of the initial entropy. The variation estimate sums square roots over shrinking intervals before the first midpoint. The lower bound on a time window may be polynomially small in the mass parameters. Only its reciprocal needs to be polynomially bounded.
* **Reapplication at arbitrary centres.** The small-ball argument reuses the entropy estimate after translation and rescaling, potentially with a time interval starting much earlier. Use of the positive power in its own derivation would be circular. Only the local entropy statement through equation (10) is reapplied. The distant tail is controlled by the translated potential in (14).
* **Local Fisher derivative.** The near split is invariant under rotations of relative velocity. In the first variation the spatially varying matrix rotates too. Both its commutators and the derivative of the separation cutoff must be retained. Formula (3) is checked on finite angular modes by the supplementary calculation. It still requires the analytic sphere estimate and the passage at the diagonal. The absorption in (9) uses mass in a ball shrinking with the cutoff. Taking a constant radius would lose one power of the cutoff.
* **Far pairs.** The drift for the split equation includes the derivative of the splitting function in the integration variable. Formula (7) moves its term back by parts. A fixed tube lower bound supplies ellipticity for all active velocities. No uniform ellipticity at large velocities is used.
* **Mass recovery.** Infinite mass at one slice forces both divergent series in the scale selection. The resulting bound on any fixed positive ball tends to zero even with an arbitrary fixed polynomial cost in the dyadic index. The smaller power alone would not suffice.
* **Finite mass.** The first two shell estimates control only a bounded range of radii on one window. The proof uses longer windows to control remote shells and a shorter one to estimate the first moment of the bulk. The sign of the outward test includes both drift contributions. The terminal estimate is repeated with arbitrary right endpoints only after energy conservation. The limit uses uniform integrability of energy, so loss of energy in the weak limit cannot be ignored.

This list identifies places to challenge. It does not amount to independent review.
## Two limiting tests for the hypotheses

These are checks of what the proof must allow, not examples of solutions.

* A smooth radial profile that equals $r^{-2}(\log r)^{-2}$ beyond $r=4$ can obey the potential bound with infinite mass. In fact its exterior potential beyond $R$ is of order $1/\log R$ while its mass inside $R$ is of order $R/(\log R)^2$. Thus the central fraction in the dyadic potential tends to zero. Requiring a central fraction bounded below independently of scale would lose this test. The argument only asks for the much smaller fraction $j^{-2}$ along a sequence of dyadic scales.
* If unit mass is spread over each shell $2^{2^n}<|v|<2^{2^n+1}$, using dilates of a fixed smooth bump, the potential is finite and mass is infinite. Most scales in a gap have an extremely small exterior fraction. Passing to a common subsequence for the two fractions is essential. To see the mechanism, write $V_j=2^{-j}U_j$. The inequalities used in the main proof give
$$
 \log(U_{j+1}/U_j)\le 1-a_j,\qquad
 \log(V_j/V_{j+1})\le a_{j+1}.
$$
Both left sides sum to infinity. The lower bound $a_{j+1}\ge a_j/2$ is used in addition to these divergences. Two divergent series alone do not ensure the desired overlapping indices.

## Why the finite-mass part still matters

The exclusion of infinite mass alone does not even imply a finite first moment for a single profile. For example a smoothed radial tail $r^{-4}$ has finite mass but divergent first absolute moment. The core in the proof is located with two bounded cutoffs until the moment bounds have actually been derived. On the final short interval the signed outward test uses the bound on the truncated first moment obtained on a smaller window, with the same endpoint. Using the full first moment as a conserved quantity before that step would require an additional argument.
