# Excitation capacity gives pathwise bounds on output photon counts

Denis Titov, 4 December 2026. This result concerns ideal monitoring of a single vacuum output. It permits arbitrary strength of excitation-conserving coherent exchange with a finite-capacity memory.

## Count processes in a fixed excitation sector

Let a bosonic mode lose photons through the sole monitored jump operator \(\sqrt{\kappa}\,a\), with constant \(\kappa>0\). An ancilla has integer excitation operator \(D\) with \(0\le D\le d\). The possibly time-dependent Hamiltonian commutes with \(a^\dagger a+D\). There is no drive, reset, unobserved loss or input flux. The conditional dynamics and photon-counting convention are those of the standard quantum-jump description. [Dalibard, Castin and Mølmer](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.68.580) · [Pseudomode setting of Pleasance, Garraway and Petruccione](https://arxiv.org/abs/2002.09739)

**Theorem 1.** Begin with any density operator supported on total excitation \(m\). Set \(\ell=(m-d)_+\). There is a joint realization of the observed cumulative output count \(K\) and the loss-only counts \(L,U\) of initially \(\ell,m\) free photons such that, simultaneously for all times,
\[
L_t\le K_t\le U_t\le L_t+(m-\ell).
\]
In particular \(L_t\) and \(U_t\) have binomial marginals with respectively \(\ell\) and \(m\) trials and success probability \(p=1-e^{-\kappa t}\). The two comparison laws are individually attainable in the model class when all integer ancilla levels from zero through \(d\) are available.

After \(j\) emissions the conditional state is supported on total excitation \(m-j\). Both the no-click Hamiltonian and its damping part preserve each sector, and applying \(a\) lowers the total by one. The predictable emission rate is \(\kappa\,\mathrm{tr}(a^\dagger a\,\rho_{t-})\), hence lies in \([\kappa(m-j-d)_+,\kappa(m-j)]\). This calculation holds for a mixed conditional state too.

Construct the three processes from the same Poisson points \((s,v)\) of unit intensity in the strip \(s\ge0,\ 0\le v\le\kappa m\). At a point, use the three pre-point rates as thresholds on \(v\). Use \(\kappa(\ell-L)\) and \(\kappa(m-U)\) for the free counts and the conditional quantum rate for the actual count. Between its own events the conditional state follows the normalized no-count equation. The construction has the prescribed actual law, since its conditional survival is the exponential of minus the integrated rate and its post-click state is \(a\rho a^\dagger/\mathrm{tr}(a^\dagger a\rho)\). If \(K=L\), every lower click is an actual click. If \(K=U\), every actual click is an upper click. When \(U-L=m-\ell\), the two free rates are equal and their next updates coincide as long as they are at that boundary. Unit increments cannot cross any of these boundaries from its interior. All counts start at zero, which proves the assertion at every point and therefore at all times.

A free population of \(s\) photons with linear death rate \(\kappa(s-j)\) has the same count law as \(s\) independent exponential lifetimes. Setting the coherent exchange to zero and preparing the ancilla at excitation \(m-\ell\) or zero gives the two extremal laws. These two preparations establish sharpness over the stated class. The comparison itself holds for a prescribed initial preparation and any exchange Hamiltonian in the class. The free-field linear loss rates have also been measured directly. [Brune et al.](https://arxiv.org/abs/0809.1511)

## Exact tail exponent with a thermal mode

For the benchmark the ancilla is an initially excited two-level atom, and the initial photon count \(n\) has probability \(2^{-n-1}\). Condition on \(m=n+1\). Thinning \(n\) independent trials by \(p\) gives a geometric count of mean \(p\), with survival \(u^k\), where \(u=p/(1+p)\). This follows by substituting \(1-p+pz\) in the initial generating function \(1/(2-z)\). Including the extra trial gives the independent sum of that geometric count and a Bernoulli variable of mean \(p\). Its survival for \(k\ge1\) is \((1-p)u^k+p u^{k-1}=2u^k\). Thus for every excitation-conserving atom–field Hamiltonian and every \(t>0\),
\[
u^k\le \Pr(K_t\ge k)\le 2u^k,\qquad
\lim_{k\to\infty}k^{-1}\log\Pr(K_t\ge k)=\log u .
\]
In particular \(\mathbb E[e^{\theta K_t}]\) is finite exactly when \(\theta<-\log u\), by the tail-sum formula. This includes arbitrary detuning or coupling strength consistent with total excitation conservation. It identifies one feature of the output law that can be determined directly from the waiting time, loss rate and initial thermal law.

## How much variance is forced by six resolved bins

Write \(S_k=\Pr(K_t\ge k)\), \(\mu=\sum S_k\), \(s_2=\sum(2k-1)S_k\), and \(R=s_2/\mu^2-1\). These sums range over all positive integers. Suppose the probabilities of \(0,\ldots,r-1\) and of \(K_t\ge r\) are given. They determine \(S_1,\ldots,S_r\) and the first two raw moments \(m_r,v_r\) of \(\min(K_t,r)\). Every admissible completion is stochastically bounded by the two thermal comparison laws above. Consequently \(\mu\ge p\) and \(s_2\le 2p+4p^2\). The upper second moment follows by adding the independent geometric and Bernoulli variables.

Holding the resolved coordinates fixed, the sign of the derivative of \(R\) in tail coordinate \(S_k\) is the sign of \((2k-1)\mu-2s_2\). This is positive for every \(k>r\) as soon as \(2r+1>4+8p\). The condition holds for \(r=6\) at every finite observation time. More formally, interpolate linearly from one coordinatewise ordered admissible survival curve to another. All intermediate curves satisfy the same stochastic inequalities. Termwise differentiation is justified by their common geometric envelope. The derivative is nonnegative along the interpolation.

The least admissible extension is \(S_k=u^k\) for \(k>r\). The greatest is \(S_k=\min(S_r,2u^k)\). Both yield bona fide probability laws, match the supplied low counts, and attain the extrema over all laws satisfying the two envelopes. This sharpness statement concerns the information supplied by the resolved counts and the comparison inequalities. For the registered data \(2u^{r+1}<S_r\), so the minimum in the greatest extension selects \(2u^k\) throughout. Put
\[
A=\frac{u^{r+1}}{1-u},\qquad C=A\left(2r+1+\frac{2u}{1-u}\right).
\]
The lower and upper limits on \(R\) are exactly \((v_r+j C)/(m_r+j A)^2-1\) with \(j=1,2\) respectively, for exact given low probabilities. At \(\kappa t=1\), outward rounding of the registered probability intervals gives a lower endpoint at least **1.6597129159** and an upper endpoint at most **1.6845477842**. The capped-count bound supplied by the registered verifier is in [1.6346117622, 1.6346118848]. The enclosure using the excitation capacity alone in addition to the same low-count data also gives \(R/B_1\ge1.8050381477\), where \(B_1\) is the no-click inactivity bound. [Rational interval computation](precision.py) · [Original registered result](six-bin-check.json) · [Activity bounds of Vu, Honma and Saito](https://arxiv.org/abs/2508.21567)

## The actual counter at resonance

For the specified Jaynes–Cummings pulse of duration \(t=1\) with \(g=\kappa=1\), an independent computation encloses \(R\) in **[1.67636232398, 1.67636232408]**. Let \(\rho(z)=\sum_K z^K\rho_K\) generate the unnormalized output states. Its generator is \(A_0+zJ\), where \(J\rho=a\rho a^\dagger\) in these units. At \(z=1\), the first and second derivatives obey the same full generator as \(\rho(1)\) with respective sources \(J\rho(1)\) and \(2J\rho'(1)\). Their traces are the mean and the second factorial moment.

For a sector \(m\ge1\), use the populations \(x_m,y_m\) of \(|e,m-1\rangle,|g,m\rangle\) and \(c_m=\operatorname{Im}\rho_{eg}/\sqrt m\). Their no-jump derivatives are \(-(m-1)x_m-2m c_m\), \(-m y_m+2m c_m\), and \(x_m-y_m-(2m-1)c_m/2\). The jump from \(m+1\) adds \(m x_{m+1},(m+1)y_{m+1},(m+1)c_{m+1}\) respectively. The vacuum receives \(y_1\). This yields a real rational generator \(A\) on the three derivative blocks.

The retained unnormalized input \(0\le n\le44\) is propagated by the degree-901 exponential Taylor polynomial with integer numerators. For \(D=901,\ h=\lVert A\rVert_\infty\), its remainder in operator norm is bounded by \(h^{D+1}/[(D+1)!(1-h/(D+2))]\). The infinity norm of the initial vector is \(1/2\). Multiplying the per-coordinate error by the number of diagonal entries bounds the error in each trace. Since \(K\le n+1\), the omitted initial tail contributes at most \(2^{-(M+1)}(M+3)\) to the mean and \(2^{-(M+1)}((M+3)^2+2)\) to the second moment. The code uses exact fractions through final outward decimal rounding. [Exact computation](moments.py)

As a second check, propagate the ordinary complex Hilbert-space Lindblad generator on two initial ensembles, one reweighted by \(n+1\). Excitation conservation on each record gives \(K=(n+1)-N_{\rm final}\) inside its starting sector. The two ensembles give the moments of this difference and reproduce the exact enclosures numerically. [Independent check](conservation_check.py)

The existing damped Jaynes–Cummings solution reconstructs the density operator for arbitrary Fock inputs. Our answer concerns the monitored output count law, its uniform dependence on ancilla capacity and the error left by finite count resolution. Earlier public PC-419 submissions study two-point and kinetic precision inequalities for other observation protocols. The all-time pathwise comparison, thermal tail exponent and finite-resolution enclosures above are the contributions proposed for review. We do not infer a universal entropy-production bound from these calculations. [Van Wonderen](https://doi.org/10.1103/PhysRevA.56.3116) · [Prior submission 77](https://github.com/OpenRSI-Foundation/physics-commons/issues/77) · [Prior submission 93](https://github.com/OpenRSI-Foundation/physics-commons/issues/93)
