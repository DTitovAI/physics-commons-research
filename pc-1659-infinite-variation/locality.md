# Viscous localization used in assembling the data

We give details because localization of the limiting hyperbolic flow alone does not justify selection from infinite-variation initial data.

Continue the flux smoothly, with bounded first and second derivatives, to all states. The heat integral equation gives a global bounded mild solution on each finite time interval for fixed $\epsilon>0$. Indeed the derivative kernel in the divergence formulation has integrable norm $C/\sqrt{\epsilon t}$. Contraction on short intervals, iterated, suffices. Smoothness for positive times follows by heat smoothing, or by starting with smooth data and using the differentiated estimates below. All localization constants use this fixed continuation. We subtract the same background throughout.

## 1. Difference estimates

Use variables $s=t/\epsilon$, $y=x/\epsilon$ in which viscosity is one. For $z=u-v$, $p=1,\infty$, and $\omega(y)=e^y$ or $e^{-y}$ or 1,

$$
 \|\omega z(s)\|_p\le C e^{Cs}\|\omega z(0)\|_p .
$$

This follows by convolution of the heat integral formula with the exponential weight. The kernel and its derivative have weighted $L^1$ norms bounded by $C$ and $Cs^{-1/2}$ for $s\le1$. Absorb the convolution on a fixed short interval and iterate. One can first use weights capped by a large constant, whose ratios are bounded by $e^{|y-y'|}$.

For $s\le1$ the nondivergence heat formula gives

$$
 \|v_y(s)\|_\infty\le C s^{-1/2}\|v(0)\|_\infty,\qquad
 \|v_y(s)\|_1\le C s^{-1/2}\|v(0)\|_1 .
$$

Indeed in the derivative formula the integral uses one derivative on the heat kernel and a bounded coefficient multiplying $v_y$. The convolution of $(s-r)^{-1/2}$ with $r^{-1/2}$ is constant. Multiply by $\sqrt s$, absorb on a short interval, then iterate. For the difference, the differentiated nondivergence formula involves $A(u)z_y$ and $(A(u)-A(v))v_y$. Hence for $s\ge1$,

$$
 \|\omega z_y(s)\|_1\le C e^{Cs}\|\omega z(0)\|_1.
$$

To see this, start the difference formula at $s-1/2$. On the last half-unit use $\|v_y\|_\infty\le C e^{Cs}\|v(0)\|_\infty$ by the preceding short-time bound starting a quarter-unit earlier and the value estimate with weight one. Only a uniform initial sup bound is needed. The resulting derivative inequality uses the same integrable kernel and a source of size $C e^{Cs}\|\omega z(0)\|_1$. This estimate does not iterate a factor depending on a large gradient through the entire history.

Returning to physical variables, for data differing to one side of a gap of width $d$, the $L^1$ and sup errors on the other side cost $C\exp((Ct-d)/\epsilon)$ times the corresponding initial difference norms. In the $L^1$ derivative estimate there is an extra factor $\epsilon^{-1}$ for $t\ge\epsilon$. Differences on both sides of an interval can be split via an intermediate initial datum. Also

$$
 {\rm TV}(V_t^\epsilon v)\le C\|v\|_1/\sqrt{\epsilon t}
 \quad (0<t\le\epsilon).
$$

## 2. Separated groups

Take $N$ pieces supported on disjoint intervals with gaps at least $2d$. Compare the joint solution to the sum of independent evolutions, adding the common background just once. On each cell bounded by gap midpoints compare the joint solution with its own piece by the one-sided estimates. Bound all the omitted tails of each independent evolution together outside its own cell by comparison with zero on two half-lines. This gives total $L^1$ and sup errors bounded by $CN\exp((Ct-d)/\epsilon)$ when masses and sup bounds of data and all partial sums are uniformly bounded. For derivatives at $t\ge\epsilon$ the $L^1$ error costs one more factor $\epsilon^{-1}$. We use integrals of the derivatives of the actual solutions on each cell, so there are no artificial jump terms. Zero masses of individual components are not required. The argument allows one piece to contain arbitrarily many pulses accumulating at a point.

Thus joint evolution is uniformly approximated by independent evolution up to a fixed sufficiently small fraction of the gap, with errors vanishing for each fixed partition when $\epsilon\to0$. The same argument around a spatial interval with constant buffer states works with bounded nonintegrable data in sup norm. For the limiting small-BV evolution one can alternatively use the local dependence estimate of [Bianchini and Bressan, §13](https://arxiv.org/abs/math/0111321). Increase the common propagation speed to cover both estimates.
