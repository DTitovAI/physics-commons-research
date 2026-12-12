# A two-site obstruction along every nonvanishing subsequence

Use the equations and constants of [the main theorem](proof.md) with
$$
 r=(I+X/2)/2,\quad \Gamma_0=r^{\otimes M},\quad
 \delta=1/8,\quad R=Y,\quad J=1,\quad
 h(t,x,m)=\langle Z\rangle_x Y,\quad
 l(t,x)=\min(1,16(\lambda_{\min}(x)-1/8)_+).
$$
Take $H=1$, a finite common Lipschitz bound $L$ large enough for these coefficients and any fixed $\kappa$ satisfying (1). Both the local and the common informative channels are present whenever $s>0$ at startup. The Hamiltonian is purely imaginary, the $Z$ observations are real and the observed rotation is real in the computational basis. The initial state is real. Conjugation of the equations and uniqueness show that $\Gamma,x_i$ stay real. In particular $\langle Y_i\rangle_\Gamma=0$ pathwise. The same holds after conditioning on the shared records.

Let $C_{aa}(t)=\mathbb E\langle a_1a_2\rangle_\Gamma$ for $a=X,Y$. For every $0\le s\le s_{\max}$ the expectation of each fixed Pauli string of length at most three differs from its initial value by at most $C t$, uniformly in $M$ and in the site indices. To see this, apply the adjoint drifts in (2). Only local terms on the support contribute. Each collective double commutator only sees sites on the support on both applications. In
$H_{\rm int}=M^{-1}\sum_{a\ne b}Y_a Z_b$
at most $6M$ ordered pairs touch a support of size three. All resulting observables have bounded operator norm after summation of the absolute coefficients. The stochastic integrals have zero expectation for fixed $M$. Likewise $\mathbb E\|x_i(t)-r\|_{\rm HS}\le C\sqrt t$ for $0\le t\le1$ by (3), since the true and predicted local signals are bounded uniformly in $M$.

Now the observed rotation and the feedback commute with $Y_1Y_2$. The collective drift applied to it is $4s^2(X_1X_2-Y_1Y_2)$, by two Pauli commutators. Thus
$$
 C_{YY}'=4s^2(C_{XX}-C_{YY})-2\kappa C_{YY}
 -2\mathbb E[(l_1^2+l_2^2)\langle Y_1Y_2\rangle_\Gamma]
 +\mathbb E\langle i[H_{\rm int},Y_1Y_2]\rangle_\Gamma.
$$
Initially $C_{XX}=1/4$ and $C_{YY}=0$. The local measurement term is $O(\sqrt t)$ by replacing $l_i^2$ by its initial value, using Lipschitz continuity and $|\langle Y_1Y_2\rangle|\le1$. The commutator equals
$$
 \frac{2}{M}\left(X_1+X_2+
 \sum_{a=3}^M(Y_a X_1 Y_2+Y_a Y_1 X_2)\right).
$$
Its initial expectation is $2/M$, and its expected change is $O(t)$ by the string estimate. Consequently
$$
 C_{YY}'(t)\ge s^2+2/M-C\sqrt t,\qquad 0\le t\le1
$$
for a.e. time with one constant independent of $M,s$. For any subsequence $s_M\ge s_0>0$ choose a fixed $0<t_*\le1$ with $C\sqrt{t_*}\le s_0^2/2$. Then $C_{YY}(t_*)\ge t_*s_0^2/2$.

For any two-site state $\rho$ with zero first $Y$ mean and any product $\eta_1\otimes\eta_2$ at trace distance in norm $d=\|\rho-\eta_1\otimes\eta_2\|_1$, one has $|\langle Y\rangle_{\eta_1}|\le d$, hence $|\langle Y_1Y_2\rangle_\rho|\le2d$. Apply this either to $\Gamma^{(2)}$ or to $\mathbb E[\Gamma^{(2)}\mid\mathcal G_{t_*}]$. Even arbitrary random product approximants have mean error at least $t_*s_0^2/4$. The obstruction concerns an individual product conditional on the record. It does not exclude mixtures of products.

This proves necessity for a guarantee over the stated class. The lower bound is at a fixed positive time and survives arbitrarily large fixed reset rates, with $t_*$ depending on those rates. There is no claim of a necessary condition for each particular input or of rate optimality as $s_M\to0$.
