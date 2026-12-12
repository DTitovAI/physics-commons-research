# A closed finite-input forecast and its errors

Use (1)–(10) of [dynamics.md](dynamics.md). The law may depend on $N$ and need not be translation invariant. Constants denoted by $c$ below are absolute, independent of the viscosity, law and cutoffs. The interval is short, with (9) chosen for an elementary bound, not optimized for numerical efficiency.

## 1. Forecast

Observe the real and imaginary parts of the initial physical Fourier coefficients at $(h,Nn)$ for $|h|\le H$, $|n|\le M$, where $H,M$ are nonnegative integers. Measurements are the joint monomial expectations of these coordinates through degree $3J$ for $J\ge1$. For fixed accuracy their number is independent of $N$. Their physical locations move with $N$. Arbitrary precision of the input moments is assumed.

Write $V'$ for the solution from the rectangular truncation of $V_0$. Use a polynomial profile $Z$ obtained by retaining orders $1,\ldots,J$ in (10) starting from that truncation. This cuts off the **input** and the number of leaves, without reprojection onto the initial rectangle. Each term of degree $j$ has support $|h|\le jH$, $|n|\le jM$. Its coefficients are computable finite integrals of exponentials times polynomials in time. Equal decay rates cause polynomial factors and no singular division. In observables replace $V$ by $Z$, expand and apply the supplied expectations. For a centered covariance subtract the product of the separately forecast means. This is a closed approximation using initial moments only. There is no claim of an exact autonomous equation for second moments.

Put
$$
 \Theta=(M+1)^{-2}+T e^{-H/2},\qquad
 D(t)=4B\big(\min\{2,\Theta/t\}+b^J\big).
$$
The linear evolution of the discarded vertical tail has $Y$ norm at most $2B/(M+1)^2$, since the mean term vanishes and the vertical heat multiplier is bounded by $e^{-(M+1)^2 t}$. For horizontal omissions use $\eta(t)\le 3/2$ in the definition of $Y$, giving at most $2BT e^{-H/2}$. Split the two omissions disjointly. The projection onto the rectangle does not increase (1). The difference of the two mild equations and (6) give
$$
 Y(V-V')\le2B\Theta+b\,Y(V-V')\le 2B\Theta+\tfrac12Y(V-V').
$$
Thus $Y(V-V')\le4B\Theta$. Using (10) on the truncation, the triangle inequality, and the independent bound $X(V-V')\le8B$, we obtain
$$
 \sum_h f_h(V-Z,t)\le D(t),\qquad
 \int_0^T\sum_h f_h(V-Z,t)\,dt\le4B(\Theta+Tb^J). \tag{11}
$$
All comparisons hold sample by sample. They account for all nonlinear generations, including interactions between newly generated modes and the initially resolved ones.

## 2. Which statistics are controlled

Use normalized physical space. For the two-point tensor $\mathbb E[u(X,t)\otimes u(X+r,t)]$ the error in $L^1_X$, uniformly in the separation $r$, is at most $8B D(t)$ by Cauchy–Schwarz and (10). Centering doubles this bound, giving in particular the Reynolds stress at $r=0$. The time integral of either error is at most $64B^2(\Theta+Tb^J)$. For a homogeneous law these tensors are constant in $X$. The same proof in Fourier variables controls the sum over all wavevectors of the errors in $\mathbb E[\widehat u_k\otimes\overline{\widehat u_k}]$ in Frobenius norm, also after centering. Spectra may be grouped into arbitrary bins.

For $k=(h,Nn)$ define uncentered modal energy and nonlinear transfer by
$$
 E_k(t)=\tfrac12\mathbb E|\widehat V_{h,n}|^2,\qquad
 {\cal T}_k(t)=-\operatorname{Re}\mathbb E[
 \overline{\widehat V_{h,n}}\cdot\widehat{L(V,V)}_{h,n}].
$$
The pressure projection drops out by solenoidality. Off the sublattice set both to zero. For the polynomial forecast use the identical cubic expression with $Z$ in all three slots. In particular this transfer is not obtained by differentiating the approximate energy. For positive times
$$
 \sum_k|{\cal T}_k-{\cal T}_k[Z]|\le c B^2 D(t)/\sqrt t . \tag{12}
$$
Here are details useful for moving frequency windows. Dualize the sum by a real Fourier multiplier $R$ with symbol bounded by one, using the real part of the complex pairing. It preserves all the needed $L^2$ and derivative bounds separately at each horizontal mode. For $A,F$ each either $V$ or $Z$, let $G=V-Z$. In Section 1 of the dynamics proof, summing the forcing estimate with the unused horizontal weight yields $\|L(A,F)\|_2\le c B^2/\sqrt t$. Pairing with $RG$ gives the desired estimate in the testing slot. In the advecting slot, (2) and $\eta(t)\ge1/2$ give $\sum_p(\|U^G_p\|_2+\|W^G_p\|_\infty)\le c D(t)$. Multiply by $\sum_q (|q|\|F_q\|_\infty+\|\partial_\zeta F_q\|_2)\le cB/\sqrt t$. In the advected slot integrate the derivative by parts onto $RA$, using incompressibility and the same forcing bound with $RA$ as advected field. These estimates are absolute before expectation. For instance $c=10^6$ suffices in (12), using $\sup_{x\ge0}(1+x)e^{-x/2}\le2$ and the bounds of Section 1. This also covers the signs of individual transfer errors even if the multiplier depends on time.

Consequently the forecast controls flux across any cutoff. In particular
$$
 \int_0^T\sum_k |{\cal T}_k-{\cal T}_k[Z]|\,dt
 \le c'B^3\big(\sqrt{\Theta}+\sqrt{T}\,b^J\big). \tag{13}
$$
Split the integral of $t^{-1/2}\min(2,\Theta/t)$ at $\Theta$ to obtain at most $6\sqrt\Theta$. For $t\ge t_0>0$ the stronger error in (12) is of order $\Theta+b^J$ with fixed $B,t_0$. The loss in (13) near time zero matters even for a signed flux observed at a fixed final time.

## 3. Two useful variants

**Vertically averaged velocity.** In the $n=0$ equation only the horizontal derivatives of the averaged flux of physical components remain. Its projected forcing difference at $h$ is bounded by
$$
 |h|\sum_{p+q=h}\big(\|G_p\|_2\|V_q\|_2+\|Z_p\|_2\|G_q\|_2\big).
$$
The sum over $h$ is at most $cB\sum_p f_p(G,t)$ by the two horizontal exponential weights. Evolve the observed initial vertical mean by heat and integrate the projected quadratic flux of $Z$ against heat. This separate estimator for the vertical mean has uniform velocity error in $L^2_x$ at most
$$
 B e^{-2H}+cB^2(\Theta+T b^J)
$$
all the way from zero. Its expected energy may use up to degree $4J$ if squared directly. The primary bounds (11)–(13) use only $3J$.

**If the entire initial energy spectrum is also known.** The modal energy balance gives a second forecast
$$
 \widetilde E_k(t)=e^{-2\nu |k|^2t} E_k(0)
 +\int_0^t e^{-2\nu |k|^2(t-s)}{\cal T}_k[Z]\,(s)\,ds . \tag{14}
$$
Its error summed over $k$, uniformly including zero, is bounded by (13). For a single shell only the initial data entering its heat contribution are required. Formula (14) is optional and uses additional initial information. The finite-input forecast in Sections 1–2 requires none of that information. With no initial tail information the energy of an omitted mode can be nonzero at time zero even for a single exact shear.

For example, $H=\lceil4\log(M+1)\rceil$ and $J=\max(1,\lceil2\log_2(M+1)\rceil)$ suffice for errors of order $(M+1)^{-2}$ in (11)–(12) away from zero and of order $(M+1)^{-1}$ in (13)–(14). Thus even as $N$ increases the spatial sampling count and moment degree for a chosen accuracy can be held fixed. This does not bound the cost of estimating the input moments from noisy or finitely sampled data.
