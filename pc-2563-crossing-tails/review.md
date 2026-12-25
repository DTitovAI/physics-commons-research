# Internal scope check and a separate test with known dissipation

## Requirements

* **Permitted observation geometry.** Two smooth disjoint position sections on a tagged ring with directions retained. The other coordinates may interact arbitrarily by smooth position forces. For the exact one-ring formula use a single signed section. When using several sections the observation stream matters. A single-cut experiment is not obtained by simply dropping alternate rows from a two-cut frequency table.
* **Only measured inputs.** The time unit and relative gap lengths are part of the experimental geometry. No temperatures, drags, hidden forces, velocities at events or multistep histories enter (1). The equal-speed comparison uses different time cutoffs. A common time cutoff would leave a leading Gaussian cost in the difference.
* **Flux and parity.** A rate of consecutive pairs counts starts per unit time and includes the directed crossing flux. A reversal exchanges the signs. Section 2 uses current from the difference of row sums. Sections 3–5 compare rates with probabilities in stationary time windows, without treating event-conditioned velocities as ordinary stationary samples.
* **Potential failures.** Recrossings are not ignored. Monotonicity is required on a subset for the lower bound. For the upper bound, paths travelling a whole gap and reversing during the short window have a smaller exponential order. A hidden state might bias the initial phase almost completely. The short bridge randomizes enough phase on the logarithmic scale needed here. Its cost would not be negligible at the linear scale if the preparation interval were too short.
* **Scope.** The two-gap formula needs unequal gaps, finite smooth bounded position forces on the torus and the stated thermal dynamics. It can give zero at zero tagged current even if there is dissipation elsewhere. It does not handle arbitrary velocity forces, unbounded forces, arbitrary surfaces or a finite time-resolution floor. These are outside the claimed class. The exact one-ring formula does not need unequal gaps.
* **Stationarity and information.** The exact single-ring result uses more dynamical structure than general coarse-record bounds. Even extremely long finite records may miss the fast events. Recovering a coefficient after subtracting a leading Gaussian cost would be ill-conditioned with noisy empirical frequencies.

## Direct finite-speed test

For constant force $\gamma b$ the invariant law has uniform phase independent of the entire velocity path, and Gaussian velocity of mean $b$ and variance $T$. In this case one can check (2) by a second route retaining the velocity flux. Fix an orientation and put $Y=\epsilon V$, $D_t=\int_0^t Y_u\,du$ and $t=\ell/s$. Average the count of starting hits over the uniform phase at fixed velocity path. On each monotonic segment change variables from phase to the crossing time. The Jacobian is $(Y_0)_+$ after time translation. Thus the intensity is the expectation of this factor times the indicator that, starting at the first cut with positive oriented velocity, the next recorded hit is the required one by time $t$. This change of variables can also be obtained by summing over the countably many open intervals of strictly positive velocity.

For monotone passages the signed Gaussian proxy is exact pathwise in this flux formula. It is
$$
 G=E[Y_0 1_{\{D_t\ge\ell\}}]=\epsilon b\,\bar\Phi(z)+\frac{C}{\sigma}\varphi(z),
 \quad z=\frac{\ell-\epsilon bt}{\sigma},\quad
 \sigma^2=W_t,\quad C=T(1-e^{-\gamma t})/\gamma .
$$
Here $\varphi,\bar\Phi$ are the standard normal density and upper tail. Any discrepancy requires a turn in the window and speed at least $s$ somewhere. The velocity range must be at least $s$. Write $V_u-b=e^{-\gamma u}(V_0-b+\sqrt{2\gamma T}\,B_{\lambda_u})$ in law, with $\lambda_u=(e^{2\gamma u}-1)/(2\gamma)$. The range is at most
$$
 (1-e^{-\gamma t})|V_0-b|+2\sqrt{2\gamma T}\sup_{v\le\lambda_t}|B_v|.
$$
The reflection bound and Cauchy–Schwarz yield
$$
 |H_{\ell,\epsilon}-G|\le 2\sqrt{T+b^2}\sqrt{2e^{-s^2/[8T(1-e^{-\gamma t})^2]}+4e^{-s^2/(64\gamma T\lambda_t)}}.
$$
This error is exponentially negligible compared to $G$. The script uses the analytic proxy, checks the error bound relative to it and evaluates the large-$z$ Mills ratio by integration by parts with the first omitted term bounding the remainder. It checks the bridge variance by endpoint projection and uses positive, zero and negative drifts, both gap orderings, and several temperatures and drags. These are deterministic decimal diagnostics. For instance dropping the damping correction from (2) would predict zero for the inferred drag in the equal-speed comparison, contradicting the test. The single-ring diagnostic subtracts the known leading coefficient to isolate the subleading term. In the estimator itself $T$ is obtained in a separate limit before this subtraction.

## Prior scope

Fritz and Seifert start from overdamped dynamics. Known entropy identities and current bounds for underdamped systems explain the last inequality once the drag-to-temperature ratio is known. The additional step here is to determine that ratio from position-only successive-event intensities, allowing an unknown tilt of the high-speed marginal. Related milestone constructions for PC-677 allow different classes of hidden dynamics or use longer records. They do not enter the derivation. No earlier submission under this task ID was found in the comparison. Mathematical review of the asymptotics is still needed.
