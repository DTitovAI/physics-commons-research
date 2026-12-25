# Internal mathematical checks

## Scope and failure tests

* The answer computes finite-pattern probabilities by convergent series for fixed subcritical iid input. It includes dependence on the full input distribution, explicit equal-mean separations and a recoverable input statistic on the line. There is no general a priori rate, universal pairwise correlation length or classification of indistinguishable inputs.
* The local experiment must keep the exterior randomness fixed over all trials. Multiplying marginal table probabilities would break the formula. Coefficients in (5) are joint differences. Thresholds at infinity cause no problem because the differences test specified finite integers.
* A useful failure of the last-bit heuristic occurs on a two-site interval with one initial particle on the left. Its prescribed arrows go right, then left, then out on the left. The last departures at each site must be allowed. In addition, the very first solo particle must move. The vacancy probability conditioned on these arrows is q cubed, strictly below q squared.
* Suppression removes sleeps only on sites queried for vacancy. It cannot be imposed on the occupied origin in the isolation test. A possible infinite suppressed process contributes zero to the vacancy calculation.
* The factor bounding a first hit is taken before any local response. The pile proof charges distinct sites and does not count paths. The two-dimensional example lies strictly below the elementary lower bound on the critical density.
* The cut decomposition uses bonds never crossed in either direction. Zero net current alone would not give independence. On the line a visited but fully vacant interior component is impossible by conservation. When the entire interval is visited the union bound may count it more than once. Current tightness gives a distributional limit, with no automatic convergence of variances.

## Reproduction

Run python3 -I -B check.py from this directory. On a three-site path the script draws a reproducible list of small conditional environments with leftward tails. It skips tables with more than 11 exposed bits. Within each retained case the code exhausts **all** local bit assignments, compares the obstruction rule to individual firings and checks both vacancy bounds. It separately tests orthant inversion with shared random inputs. A separate rational absorbing chain checks cuts by comparing crossing flags with products on all subintervals for lengths through three. It also verifies the two numerical separations. These are finite internal tests, without independent expert review.
