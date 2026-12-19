# The first scan needs only three point values

For axis [111] the four centers (each occurs six times) are $\sum_i\sigma_i q_i/3$ over the signs of product one, with $q=2(P_{23},P_{31},P_{12})$. The sum is zero. Denote their monic polynomial by
$$
 P_4(w)=w^4-bw^2-cw+d_0 .
$$
Write $\mu_j$ for the mean of their $j$th powers. We have $b=2\mu_2\le4/9$ since $\sum q_i^2\le2$, and $c=4\mu_3/3=8q_1q_2q_3/27$. AM–GM gives $|c|\le 8(2/3)^{3/2}/27<1/6$ and $|d_0|\le\mu_2^2\le4/81<1/20$. We will allow the entire box $[0,1/2]\times[-1/6,1/6]\times[-1/20,1/20]$.

## A uniform secant calculation

Write $Q_4$ for the other quartic. At $w=z+i$ the first profile is $-\operatorname{Im}(P_4'/P_4)/4$ by logarithmic differentiation, with multiplicities allowed. Let $(f_1,f_2,f_3)=(-w^2,-w,1)$. Define the row
$$
 M_j(z)=\operatorname{Im}\left((f_j'Q_4-f_j Q_4')\overline{P_4 Q_4}\right).
$$
Its product with the vector of coefficient differences $(\Delta b,\Delta c,\Delta d_0)^t$ equals $-4|P_4 Q_4|^2$ times the profile difference. This follows by expanding the numerator of the difference of logarithmic derivatives around $Q_4$. For actual quartics all the factors are evaluated a unit distance above the real axis, so $1\le |P_4|,|Q_4|$ and both are bounded on the window.

For the three rows in the order $-1/2,0,1/2$, the negative of the determinant exceeds 400 everywhere on the product of the two boxes. Here is an exact finite certificate. Substitute $b=u/2,c=(2v-1)/6,d_0=(2x-1)/20$ with independent unit variables for both quartics. Expand the negative determinant over the rationals. Its separate degrees are $(3,3,3,5,5,5)$. Change to the tensor product Bernstein basis of these degrees. In degree $n$ the coefficient of $X^k$ at Bernstein index $j$ is zero for $j<k$ and $\binom jk/\binom nk$ otherwise, by the binomial theorem. Apply this identity in each variable. [check.py](check.py) clears denominators, computes all 13,824 coefficients by integer sums and verifies the minimum
$$
 2390963939142659/5308416000000>400.
$$
The basis functions are nonnegative and sum to one, proving the bound for the entire box. See the [replay](checks.txt). The code also compares the cleared identity directly with the original sum on two quartics, one with a triple root.

## Perturbations and the norm

Allow each of the three detunings to change by at most $10^{-8}$. Then $|w|<6/5$. On the whole product of boxes the bounds on a quartic and its first two derivatives are $4,9,19$ respectively, and those on any $f_j$ and its first two derivatives are $2,3,2$. Hence entries are smaller in absolute value than $(3\cdot4+2\cdot9)16=480$, and entry derivatives are bounded by $(2\cdot4+2\cdot19)16+30\cdot72<3000$. The determinant changes by at most $18\cdot500^2\cdot3000\cdot10^{-8}=135$. Thus the inverse matrix is uniformly bounded. The three profile differences control the coefficient differences linearly. Conversely the row formula bounds the full first profile difference by a constant times the coefficient differences.

The coefficients also control the differences of $U,W,B$ of [invariants.md](invariants.md) by Newton identities through degree four. Exact equality identifies the unordered magnitudes of $q$ and their signed product: the centered squares $y_i=q_i^2-U$ have sum zero, second sum $B$ and third sum $3W^2-3U^3+3UB/2$. The roots of the resulting cubic give the centered squares. Match magnitudes by a permutation and use even sign changes, using a zero entry to adjust parity if needed.

Thus the [111] reduction is uniform even at multiple centers. In contrast symmetric averaging at opposite detunings alone loses the odd information: reflection of every center reverses $c$ while preserving all such averages.
