# Rays, moderate deviations and a solvable spin-chain test

Notation and the exact identities (1)–(6) are from the [comparison theorem](proof.md). The function $\mathcal H=K*S/2$ is the deviation with the time-ordered background subtracted. The two time arguments below always refer to a fixed separation $x$ during the convolution.

## A. Which rays can be changed by the thermal convolution?

Write $c=2\pi/\beta$. Take $x=\lfloor vt\rfloor$. Suppose
$$
 -t^{-1}\log(S(x,st)/4)\to R_v(s)
$$
uniformly for $|s-1|\le\delta<1$, with continuous finite $R_v$ and $R_v(1)<c\delta$. Then
$$
 -\lim_{t\to\infty}t^{-1}\log\mathcal H(x,t)
    =\min_{|s-1|\le\delta}\big\{ R_v(s)+c|1-s|\big\}.         \tag{7}
$$
Indeed $K(t(1-s))$ is between fixed positive constants times $e^{-ct|1-s|}$, and the portion outside this interval costs at least $c\delta$ by boundedness of $S$. Bound the integral inside from above by its length times the exponential estimate and from below on a fixed small neighborhood of a minimizer. The Jacobian $t$ is subexponential. Without the strict inequality at the center the discarded part requires separate control.

In a ray description $R_v(s)=s I(v/s)$, the derivative in $s$ is $I(w)-w I'(w)$, $w=v/s$. Hence a Lipschitz constant less than $c$ on the interval makes (7) equal to $I(v)$. In particular for a $C^1$ rate vanishing on the inner side with $I'(v_B)=0$, this holds sufficiently close to $v_B$ if the stated uniform convergence is available across the front. On a differentiable ray branch of the **output** rate $J(v)$ one always has
$$
                  |v J'(v)-J(v)|\le c                         \tag{8}
$$
when ray limits exist on an open interval. Compare times $t$ and $st$ at the identical site in (6), take limits to get $|sJ(v/s)-J(v)|\le c|s-1|$ and differentiate at one. This step uses no asymptotic derivative interchange. A pure power $J(v)=a(v-v_B)^{1+p}$, $v>v_B\ge0$ and $p\ge0$, can hold only where $a(v-v_B)^p(p v+v_B)\le c$. Equations (7)–(8) clarify how a logarithmic slope constraint can be effective far ahead even when it does not select the exponent at the front. They do not impose a universal chaos bound on the positive squares themselves.

There is also a direct comparison closer to the front. Suppose $v_B>0$, $p>0$ and
$$
 -\log(S/4)\sim D=a d^{1+p}/t^p,\qquad d=x-v_Bt,
$$
along **every** sequence with $d/t\to0$, $d>0$, $D\to\infty$. For $|u|\le 2D/c$, one has $D=o(d)$ and $t+u\sim t$, so the hypothesis gives $-\log(S(x,t+u)/4)=(1+o(1))D$ uniformly by the sequence criterion. The excluded kernel mass is $O(e^{-2D})$. Integrating inside, with a fixed subinterval for the lower bound, proves $-\log\mathcal H\sim D$. In a finite-range spin chain the same conclusion follows if the input law is given for any $C_a$ by (1). No fixed-amplitude scaling function is inferred.

## B. Explicit change of the far tail

Take a chain with Pauli matrices and $H=-\tfrac12\sum_j(X_jX_{j+1}+Y_jY_{j+1})$, probes the occupation projections at $0$ and $x$. Open intervals can be used before the infinite-volume limit. The Jordan–Wigner transformation gives hopping $-1$, dispersion $-2\cos k$ and a quasi-free Gibbs state with one-particle covariance $Q=(1+e^{\beta h})^{-1}$ for one-particle Hamiltonian $h$. These facts also follow by diagonalizing the hopping matrix in the ordered occupation basis, where nearest-neighbor hopping introduces no intervening fermionic signs. Occupations are number bilinears.

The commutator is the second quantization of $B=[P(t),P_x]$ for rank-one projections. With $b=|\langle x|e^{-ith}|0\rangle|^2=|J_x(2t)|^2$ one has $\|B\|_{\rm HS}^2=2b(1-b)$. In a basis diagonalizing $Q$ the thermal occupation variables are independent. Contracting the two bilinears gives
$$
 U=|\mathrm{tr}(QB)|^2+\mathrm{tr}(Q B^\dagger(1-Q)B).
$$
Here $\kappa I\le Q\le(1-\kappa)I$, $\kappa=(1+e^{2\beta})^{-1}$. Thus $\kappa^2\|B\|_{\rm HS}^2\le U\le 3\|B\|_{\rm HS}^2$ using rank at most two. The bounds survive the thermodynamic limit. For every $v>2$, (1) gives all the split squares the common decay rate
$$
 I(v)=2v\,\mathrm{arcosh}(v/2)-2\sqrt{v^2-4}.
$$
In particular $I(2+d)\sim 4d^{3/2}/3$. This is a temperature-independent outer ray law of a free model, with $p=1/2$. The density signal can also decay inside the cone.

For completeness at scaled time $st$ with $0<s<v/2$ the rate relative to $t$ is
$$
 R_v(s)=2v\,\mathrm{arcosh}(v/(2s))-2\sqrt{v^2-4s^2}.
$$
To see uniformity on compact subintervals, use the integral of $e^{i(xk-2st\sin k)}$ over a period divided by $2\pi$. Shift to $k+i\alpha$, $\cosh\alpha=x/(2st)$. With $B_t=\sqrt{x^2-4s^2 t^2}$ the factor outside is $e^{-x\alpha+B_t}$. The remaining integrand is $e^{-B_t(1-\cos k)+ix(k-\sin k)}$. On putting $k=z/\sqrt{B_t}$ the normalized integral is asymptotic to $1/\sqrt{2\pi B_t}$ by Gaussian domination, since $B_t\asymp t$. The same contour gives the exponential upper bound without the prefactor uniformly down to $s\downarrow0$. At $s=0$ the signal vanishes for $x>0$. Negative times have the same Bessel modulus and a greater convolution cost for the same absolute time.

For $|s|\ge v/2$, boundedness alone gives kernel cost at least $c(v/2-1)$. On $0<s<v/2$, $R'_v(s)=-2\sqrt{v^2-4s^2}/s$ increases to zero. The minimum of $R_v(s)+c|1-s|$ is at $s=1$ up to $v_*=\sqrt{4+(\pi/\beta)^2}$ and at $s=v/v_*$ thereafter. It is strictly below the cost at $v/2$. This proves the required localization for (7)'s integral argument without any convergence requirement inside the free cone. In particular the small-$s$ tail is negligible by the contour bound and $S\le U$. The result is
$$
 J(v)=
 \begin{cases}
 I(v),& 2<v\le v_*,\\
 2v\,\mathrm{arsinh}(\pi/(2\beta))-2\pi/\beta,&v>v_* .
 \end{cases}                                                   \tag{9}
$$
It joins tangentially and saturates (8) on the linear branch. This is an explicit finite-temperature crossover for the background-subtracted four-point function.

## C. Why the disconnected subtraction matters

The actual $\Delta=F_d-F$ of the same chain is exponentially small at every fixed $v>2$. To check this, move the four Gibbs roots together around the trace. The result is an ordinary thermal expectation of four bilinears at times with imaginary offsets of magnitude at most $\beta$. The two sets of insertions at each site are separated within a set by half the thermal circle. In the free thermal state expansion into pair contractions follows from independent diagonal fermion occupations (Wick's rule). Terms with no cross contraction give precisely $F_d$ because the bilinears are even. Every other term has at least two cross contractions. A cross contraction is a Fourier integral with real-time phase $\pm kx\pm 2t\cos k$, bounded imaginary-time factors and multiplier $Q(k)$ or $1-Q(k)$. Moving the momentum by $\pm i h_0$ in the direction damping the spatial factor gives
$$
 |\Delta|\le C_{\beta,h_0}\exp(-2h_0 x+4t\sinh h_0),
 \qquad 0<h_0<\mathrm{arsinh}(\pi/(2\beta)).
$$
The strip avoids the Fermi poles since $2\sinh h_0<\pi/\beta$. Choose $h_0$ small enough for $d_v=2h_0v-4\sinh h_0>0$. Also $F_d>0$, since each split density norm squared is at least the square of its thermal expectation, $1/4$ here.

Append an independent zero-field nearest-neighbor classical Ising spin per site, Hamiltonian $-J_0\sum Z_j Z_{j+1}$, and multiply each probe by the local projection $(1+Z_j)/2$. These projections are static and commute. Their joint expectation is $(1+r^x)/4$, where $r=\tanh(\beta J_0)$ by the two-state transfer matrix. Thus at positive separations
$$
 C'_a=(1+r^x)C_a/4,\quad \mathcal H'=(1+r^x)\mathcal H/4,\quad
 F'_d-F'=\big[(1+r^x)\Delta-r^x F_d\big]/4 .
$$
Choose a finite $J_0$ so large that $0<-v\log r<\min(d_v,J(v))$. The last expression is then asymptotic to $-r^x F_d/4$, whereas the positive probes retain their original rates. This example changes the raw four-point tail at will over an interval without changing the positive-square rates. It is a counterexample to an unconditional transfer using just locality. It has a static spectator and makes no claim about a generic chaotic phase or a regime obeying all the hypotheses of the chaos bound.
