# Polynomial size of the active list

The issue is to encode components using particles from the prescribed density. A bound on rank after taking an uncontrolled limit would not suffice. All estimates below are for $X=K/h$ sufficiently large. Use the mixed fixed-$n$ state of §4 of [the main proof](proof.md), with $n\le X^{12}$, $T+P\le X^{60}$, $G_2+G_4\le 2 X^{30}$. Its density $v$ is bounded by $C h^{-3}$ and supported in at most $K$ cubes of total volume at most $X^{10}$. We keep the argument independent of the diameters of the union and of distances between the cubes.

## Smoothing individual states

Take a spectral decomposition into normalized pure components. Convolve each wave function in all $n$ spatial coordinates independently with the same nonnegative smooth radial probability kernel of radius $a=X^{-3000}$. This is a contraction preserving antisymmetry. Keep the results unnormalized at first. The trace $Z$ after convolution satisfies
$$
 0\le 1-Z\le C a^2 T\le C X^{-5940}
$$
by the product Fourier multiplier and $1-|\widehat\eta(a\xi)|^2\le C a^2|\xi|^2$. Kinetic energy is nonincreasing. Jensen's inequality before integrating the pair potential and Newton's theorem for the radial difference of two independent shifts show that the unnormalized pair energy is nonincreasing as well. Divide the mixture by $Z$, reweighting each normalized smoothed component by its squared norm times its former weight divided by $Z$.

Call its density $v_a$. The mean of the squared $L^2$ differences of original and unnormalized smoothed wavefunctions is at most $C a^2 T$ by Jensen on independent centered translations and the $H^1$ translation estimate along the displacement. Equivalently use $1-\prod_i\widehat\eta(a\xi_i)\le C a^2\sum_i|\xi_i|^2$ with a real even kernel. Thus by Cauchy–Schwarz on the wavefunctions and normalization,
$$
 \|v_a-v\|_1\le C n(a\sqrt T+1-Z)\le X^{-2900}.
$$
For a uniform bound on the derivatives of individual **normalized** components one must deal with small norms. Drop the components whose squared norm after smoothing is less than $1/2$ before final renormalization. Their total original probability is at most $2(1-Z)$. This adds at most $C n(1-Z)$ to the displayed density estimate, with the same final power, and costs at most $C X^{60}(1-Z)$ in energy. Use $v_a$ henceforth for the retained normalized mixture. Differentiating the convolution in the first variable and applying Cauchy–Schwarz with values in the other variables gives bounds $C_q a^{-3/2-k}$ in the other-variable $L^2$ norm, for derivatives $k\le2$. Thus each normalized marginal density has $C^2$ norm at most $C_q n a^{-5}\le X^{15020}$.

## Translation and reduction

Average rigid translations of the resulting components against a smooth probability kernel of radius $s_0=X^{-400}$. Both energies are unchanged by this translation. The new mean density differs from $\eta_{s_0}*v$ in $C^1$ norm by at most $C s_0^{-4}X^{-2900}\le X^{-1200}$. We needed the longer translation scale for this derivative estimate. The total support enlargement is at most $a+s_0<h/2$.

On each cube take a spatial net of mesh $X^{-16000}$. Retain the mean densities and first derivatives on the net and the single total unsubtracted energy using a finite convex combination, with at most $X^{50000}$ terms. Indeed the number of coordinates is at most $C K(1+L X^{16000})^3$ times four plus one. A finite-dimensional integrable expectation lies in the convex hull of the range up to null sets, by supporting hyperplanes and reduction to the relative interior. Alternatively approximate the expectation to arbitrary accuracy and apply Carathéodory, using tolerance $X^{-200}$ in every coordinate and in energy. The uniform second derivative bound shows the resulting $v'$ satisfies the $C^1$ estimate in (5) throughout space. No gradients of the external remainder enter these estimates.

Finally $\sqrt\rho$ has Hölder modulus $C G_4^{1/4}|x-y|^{1/4}$, and the cutoff derivative is $O(h^{-1})$. With $a_i\le h^{-3}$ on each cube and zero extension across the gap this gives $\|\eta_{s_0}*v-v\|_\infty\le X^{-70}$. Therefore $\|v'-v\|_\infty\le X^{-60}$, $\|v'-v\|_1\le X^{-50}$. By (3) in the main proof and Cauchy–Schwarz for $D$, the change of direct subtraction is less than one, as is the increase of unsubtracted energy. These costs are absorbed by $CB$. The constant $c_0=50000$ is deliberately loose. All statements involve a finite mixture at the original $n$.
