# Additional checks and a signed interval for the viscous cell

12 December 2026 · Supplement to the [fixed-pair argument](fixed-pair.md), §§2 and 7. This is a second calculation by the same research effort. Independent review is requested.

## A direct test at positive viscosity

Let $m=L=4$, $n=8$, $A=B=C=1$ in the isolated periodic cell. Scale its entire initial velocity by $\rho\in[0,1]$. For the plus-minus difference of averaged instantaneous nonlinear inputs, the following **one-sided bound for an actual time interval** holds:
$$
 \Delta J_{\rm cell}(\tau;\rho)\ \ge\ \frac{\rho^6}{16}\tau^3
              \quad (0\le\tau\le10^{-10}).
$$
This conservative interval suffices for the limiting argument. It does not estimate a practical flux in the full three-dimensional field. With equal small $A=B=C=b$ as needed for the initial class, simply replace $\rho$ by $b\rho$. A still smaller terminal time can be chosen for the local comparison.

First, [viscous_audit.py](viscous_audit.py) computes the coefficients in the original coordinates rather than the two complex envelopes of the proof. The horizontal velocity has factor $\exp(-64\tau)$ and Fourier coefficients $-i B_p$ at time zero. For the vertical Fourier series $w_k(\tau)$ the nonlinear term is
$$
 H_k(\tau)=-e^{-64\tau}\sum_p B_p\cdot (k-p)\,w_{k-p}(\tau),\qquad
 w'_k=-|k|^2 w_k+H_k .
$$
The horizontal modes give zero input to the unit shell. Use $\sum_{|k|=1}w_{-k}H_k$ and average over the two finite laws. The code compares all lower powers with zero and the leading powers with §7 and the original carrier calculation at $L=4,6,8$. Each Taylor coefficient needs only finitely many frequency shifts. Only the $L=4$ coefficient $137/2048$ is used in the interval below. In particular, the computation of a subsequence of even orders is not relied on to prove the nonvanishing result for general $L$.

## Control of the remainder

Expand the vertical equation by the number of transport insertions, leaving the heat semigroup intact. The sum of the absolute Fourier coefficients of the start is at most $2\rho$ and its frequencies have $|k|_1\le17$. Each further transport changes this radius by at most eight. At step $j+1$, the column sum of the drift in absolute value is bounded by $\rho(17+8j)/2$, since each of the four shifts has horizontal weight at most $\rho/4$. The ordered simplex contributes the factorial denominator. Thus the term with $j$ insertions has absolute Fourier sum at most $2\rho(9\rho\tau)^j$. This is also a majorant of the sum over paths taken in absolute value. Convergence with any fixed number of spatial derivatives follows from the linear support bound for $9\tau<1$. Hence the expansion represents the unique smooth passive evolution.

In the unit-shell pairing, the last unintegrated drift, apart from its exponential, has each matrix entry of size at most $\rho/4$ since $B_p\cdot(k-p)=B_p\cdot k$ and $|k|=1$. Use the product of the two absolute Fourier sums. The difference of expectations at total integrated insertion count $d$ therefore has absolute value at most $2(d+1)\rho^3(9\rho\tau)^d$. For $d<3$ it vanishes exactly, since the dependence on the sign is at most quadratic, and the power of $r$ is $d+1<4$.

For $d=3$ replace all heat and horizontal decay factors by one. The product on each path then changes by at most $M\tau$ in absolute value, with $M=2(17+24)^2+4\cdot64$. Indeed the heat durations sum to $\tau$ on each of the two legs, and there are four horizontal factors including the unintegrated one. Use $1-e^{-x}\le x$ for $x\ge0$. With the factors set to one, the term is exactly $(137/2048)\rho^6\tau^3$. At $9\tau\le1/100$, the sum from $d=4$ up is at most $12\rho^6(9\tau)^4$ by a differentiated geometric series. In particular
$$
 \left|\Delta J_{\rm cell}-(137/2048)\rho^6\tau^3\right|
 \le (8\cdot9^3 M +12\cdot9^4)\rho^6\tau^4
 =21178908\,\rho^6\tau^4 .
$$
The claimed bound follows. The same sign persists under the nonnegative cutoff average and strictly positive time weights. The proof for the random fields still needs the scale comparison and the choice of a sufficiently large separation ratio.

## Other points checked in the manuscript

* In [the periodic comparison](upper.md), the transpose term is paired after Leray projection. For each pair of blocks the identity $\mathbb P((\nabla v_l)^T g_m)=-\mathbb P((\nabla g_m)^T v_l)$ follows by subtracting a gradient. Summing first over the higher scale leaves a geometric low-frequency cost of order $N^{1-2h}$. In the second derivative the high frequencies of the transported pressure block cannot be discarded. Their sum costs at most $C\sum_{l\le N}l^{1-2h}N^{1-2h}$, consistent with (5). For $h=1/3$ only the first derivative bound on low stress requires the octave count.
* The quartic examples in [the lower bound](lower.md) require separation by multiples of eight. A shift by two in a carrier product cannot reach another active frequency. For the error in the [noisy data](noise.md), matching a tensor uniformly over positions is essential. Pointwise samples at finitely many locations alone do not give this observation model.
* For [the moving cutoff](moving-cut.md) the unprojected variation in (19) must retain the pressure term, while the projected variation suffices for comparison against a solenoidal difference. The cubic remainder uses $q^{3/2+h}\lesssim N^h$. The extended range in [the viscosity window](zoom.md) uses extra positive-time control derived there. These are different regimes.
* For the fixed pair the constant velocity is determined without the current-scale random marks. Conditional on the geometry and all other marks, the direction and translated phase still have the required laws. When taking a limit in (26) one uses $q_j\ge Q$, so the errors tend to zero uniformly even at the first index. The integral tail is controlled by $|\nabla G(y)||y|$ for flux and $|\Delta G(y)||y|^{2/3}$ for dissipation. The local mild limit uses $2h<1$ for the Oseen kernel at infinity. These arguments are analytical and are not automated by the finite checks.

The time $\tau$ here is the cell time. In the whole-space result the corresponding physical time is $\tau q_j^{-2/3}$. The estimates do not give a positive constant lower bound for accumulated energy as $j$ grows.
