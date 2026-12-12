# A finite-order test for sampling risk

The [space-time proof](records.md) can be used without knowing whether saturation occurs. This also quantifies the effect of pooling multiple records, with no independence assumption.

Fix even $p\ge2$, $q>p$, and suppose the local law (1) there holds at just $p,p+2,q$ with $0<\zeta_q<q$. Consider at most $C r^{-\sigma}$ stationary time records of duration at most $C r^{-\tau}$ each, $\sigma,\tau\ge0$. Each record has the same marginal field law. Use deterministic nonnegative weights adding to 1 to pool the empirical $q$th moments. Put
$$
 b_0=\zeta_p-3-\sigma,\qquad
 b_1=(\zeta_p+\zeta_{p+2})/2-4-\sigma-\tau,\qquad
 d=\min(b_0,b_1)-p\zeta_q/q .
$$
If $d>0$ the pooled estimate divided by $S_q(r)$ tends to zero in probability. For every $0<d'<d$ events of probability $O(r^{d'})$ carry all but $o(S_q(r))$ of its expectation.

To verify this take $h>\zeta_q/q$ close enough to $\zeta_q/q$ that $\min(b_0,b_1)-ph>d'$. Take the relative power half-width $\epsilon$ in the band decomposition sufficiently small for both strict inequalities
$$
 (1-\epsilon)qh>\zeta_q,\qquad
 (1-\epsilon)\min\{\zeta_p-3-ph,\ (\zeta_p+\zeta_{p+2})/2-4-ph\}
       >d'+\sigma
$$
and also
$(1-\epsilon)((\zeta_p+\zeta_{p+2})/2-4-ph)>d'+\sigma+\tau$.
All hold strictly at $\epsilon=0$. Apply the union bound in (5) of the record note over both records and bands. Off the resulting exceptional set, use the same middle-field bound on every record and average the nonnegative remainder estimates with the stated weights. This proves the claim. No assumption on exponents at all larger orders is used in this step.

In particular, to have a nonvanishing probability of reaching even a fixed positive fraction of the ensemble moment one needs
$$
 \min\{\zeta_p-3,\ (\zeta_p+\zeta_{p+2})/2-4-\tau\}
                   \le \sigma+p\zeta_q/q .
$$
In the finite-saturation case sending $q$ to infinity first and $p$ second recovers the necessary budget $\sigma+\tau\ge S-4$ for representativeness at arbitrarily large fixed orders. This is a bound for ordinary empirical moments under the stated inertial scaling and spectral forcing assumptions. It is not an impossibility result for inference from additional dynamical information.
