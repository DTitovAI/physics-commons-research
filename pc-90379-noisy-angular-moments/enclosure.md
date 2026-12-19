# Enclosure and internal checks

Run python3 check.py with assertions enabled. Every bound uses rational arithmetic. The file checks scalar constants. The arguments about positive measures and harmonic continuation are written proofs.

1. Integrating the binomial expansion in the definition of $a$ gives
$$
 a(s)=\frac{\pi s}{4}\sum_{j\ge0}\frac{\binom{2j}j\binom{4j}{2j}}{64^j(2j+1)}s^{2j}.
$$
Indeed the integral of $t^{2j-1/2}(1-t)^{1/2}$ is $\pi\binom{4j}{2j}/(2\cdot16^j(2j+1))$. All coefficients inside the sum are in $(0,1]$, giving the geometric bound after 24 terms. In particular $a(s)>\pi s/4$ for $s>0$. The rate $s$ is strictly smaller than $4\alpha/\pi$, consistent with a larger ambiguity when only finitely many moments are supplied.
2. Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by tangent addition and the angles' quadrants. Use alternating bounds, and the positive series for $\alpha=\operatorname{arctanh}(1/3)$ with geometric tail.
3. The equation for $Z$ is strictly increasing since $\sinh Z>Z$ on the positive axis. Enclose its root by the two rational endpoints in checks.txt. Evaluate $\sinh,\cosh$ and $H/(4A)=\sum_{j\ge0}Z^{2j+1}/((2j+1)(2j+1)!)$ by positive series. Twice the first omitted term after 15 terms bounds every tail by the term ratio for arguments below 2. Bound the claimed coefficient $C_*$ by comparing $\sinh(C_*s/k)$ with $2\pi A/(k-H)$ at both ends in the adverse directions.

## Attempted failure modes

- Removing the degree constraint would give a different slope. The nonzero contact gaps and the expansion at infinity are both used here. At the other extreme the formula for $d$ at $s=1$ reduces to $1/\sqrt{1-x^2}$, in agreement with the interval-only polynomial growth rate.
- The ellipse used in the disk proof extends outside the unit circle at each real end. Direct coefficient bounds would lose an exponential there. Subtracting the low Laurent terms in §2 of proof.md removes exactly the nonnegative powers after multiplication. Bounding the remaining negative powers needs no moments above order $N$.
- A small moment perturbation alone might violate positivity. The lower proof first fixes a contrast below one, then takes large order. Its correction is small in essential supremum, including on the tails of the reference. The exact data are protected by omitting coordinates of orders zero to two in the extension.
- A root of only one of the determinants could give a misleading upper bound. The reference gaps and the limiting disk constrain both at all real phase velocities, including the logarithmic endpoints. The lower bound uses a real one-dimensional mixing equation at imaginary frequency and therefore gives actual zeros.

These are internal checks. Independent review of the analytic argument is requested.
