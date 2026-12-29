# Verification of the converse and coding reduction

## A second derivation of the rate formula

This check uses the same analytic input, namely (5), (6), (8) in [the main proof](proof.md). It bypasses the linear programming argument for coding. It is an internal check and shares the whole-line estimates with the main proof. The method is the information spectrum of [Verdú and Han](https://web.mit.edu/6.441/www/reading/IT-V40-N4.pdf).

For any finite channel $W$, give its inputs distribution $p$ and write $q=pW$. On the support of $q$ set $J(c,y)=W(y|c)/q(y)$. Define
$$
 T(e)=\sup\{t>0:\text{ for some }p,\ \Pr_{pW}(J\ge t)\ge1-e\}.
$$
Here the probability uses the joint law, and symbols of zero marginal are ignored. This is at least one using a single input.

**Direct coding.** Draw $m$ letters independently with law $p$. For output $y$, accept the first letter passing $J\ge t$. Under the true letter the probability of failure of this test is at most $e$. Each other letter, conditional on $y$, passes with probability at most $1/t$ because its mean ratio is one. The resulting average error is at most $e+(m-1)/t$. Taking $m=\max(1,\lfloor t/n\rfloor)$, fixing the code by averaging, applying the physical binning and using (8) loses at most $1/n+n^{-2}$ in error. The one-message case needs no test.

**Converse without solving an LP.** Let $p$ be the empirical distribution of the rounded messages of a per-word code of size $M$. Keep repeated rows. For the scores $t_i(y)$ of §6 in the main proof, $\sum_i t_i(y)\le A_n$ pointwise. Their expected success is at least $1-e-\eta_n$, with $\eta_n\le n^{-2}+O_P(n^{-5})$. Their contribution on the event $J<t$ is at most
$$
 \frac1M\sum_y tq(y)\sum_i t_i(y)\le A_n t/M .
$$
On the other event their contribution is at most its probability. Taking $t=M/(n A_n)$ gives $T(e+\eta_n+1/n)\ge M/(n A_n)$. This proves the same regularized expression directly with $T_n$ in place of $L_n$, including the diagonal choice of errors and the duration argument of §7.

**Cross-check on every table.** For a feasible threshold set $u_c=tp(c)$ and $R_{cy}=u_c\mathbf1_{\{J(c,y)\ge t\}}$, zero on ignored symbols. Since $t\le J$ on the kept entries, $\sum_c R_{cy}\le1$. Thus $T(e)\le L(e)$. Conversely take an optimizer of (11), $p=u/L$, and the test $R_{cy}/u_c$ on positive entries of $u$. Its expected acceptance on $J<\delta L$ is at most
$$
 \sum_y \delta q(y)\sum_c R_{cy}\le\delta .
$$
Consequently $T(e+\delta)\ge\delta L(e)$ for $0<\delta<1-e$. Taking $\delta=1/n$ verifies the asymptotic equivalence without claiming an equality of finite optima. The exact arithmetic tests in [program.py](program.py) include the latter construction.

## Attempts to falsify stronger statements

* A three-letter channel outputs one of the other two letters uniformly. Any two rows have intersecting support. An ordinary zero-error code therefore has size one. The optimum of (11) is $3/2$ by using weights $1/2$ and setting the test equal to one on the support. The upper bound follows by summing the column caps on these entries. This rules out equating finite optima. The lost factors $A_n$ and $2n$ in (4) grow only polynomially.
* One cannot replace the order of limits for free. As a separate example let a channel with $2^n$ distinct inputs reveal the input except for a common erasure with probability $1/\log(n+2)$ for $n\ge2$. Its reliable rate is one bit per slot. Any ordinary code of size at least two has error at least $1/(2\log(n+2))$, which eventually exceeds $1/n$. A prescribed error sequence can change the answer. This example is a check on the logic of the proof, not a claim about erasures in the fiber.
* The energy constraint alone does not control the fourth power of the launch energy. A launch energy proportional to an integer $j$ with probabilities proportional to $j^{-3}$ has a finite first moment and infinite fourth moment. This checks the need for the logarithmic estimate in §5 of [the energy converse](converse.md). The finite-alphabet step is made after the mean-to-per-word reduction, whose increase in duration must be accounted for.
* Deleting one observation coordinate without a density or tail bound can cost the whole message. In (2) the independent complex Gaussian noise gives a bounded **conditional** density even after the other coordinates are known. Using a disk of radius $n^5$ incurs a polynomial score budget. A bound on the unconditional density alone would not justify this step.

## Analytic dependencies and scale checks

For the deterministic power ball the constants in (U2) are eventually admissible because $\log B/(1+nP)$ diverges. In (U4) a shell at frequency $F$ uses an energy window of size $R(F/N)^{4/3}$. Taking one derivative in the tail leaves a dyadic factor $(F/N)^{-1/3}$, still summable. The local mass flux uses the smaller weighted first derivative obtained by integration by parts. An unweighted bound of order $T^{3/2}$ for that derivative would be too large.

For the finite approximation, the square of the amplitude bound grows like $n^{12/5}$, while $\log N$ has order $n^4$. The exponentially small column error, time error and rounding error require successively larger exponents. A direct count of absolute Brownian increments or a Gronwall exponent using the global $H^1$ bound in (9) would not work. The column truncation uses the whole untruncated driver first, then multiplication by the local cutoff.

These are asymptotic comparisons. The displayed meshes do not provide a feasible simulation. Already at $n=8$ the nominal harmonic cutoff is $2^{4096}$. No instance of that size was computed. The checks of small rational channels only test the coding step. The most important remaining points for independent scrutiny are the stochastic localized estimates (L5)–(L9), their uniformity at (U2), and the passage from physical observations to (8).
