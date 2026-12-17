# Same sheets, same total spectrum, three different residuals

These are exact stationary homogeneous balanced ideal RMHD shear ensembles in any guide field. They have no cascade or drive. They test the information in the sheet statistic, outside the nonzero-flux hypothesis of [the theorem](proof.md).

Use the $2\pi$ torus. Set $S(y)=\operatorname{sgn}\sin y$ and take independent uniform shifts $U,V$. Define
$$
 z^+=e_x(S(y+U)+f(y+V)),\qquad
 z^-=e_x(-S(y+U)+g(y+V)).
$$
All transport products have zero divergence, the guide derivative vanishes and the pressure is constant. Thus even the discontinuous fields solve the equations distributionally. Take
$$
 f(y)=\sqrt2\sum_{n\ge1}\varepsilon_n n^{-3/4}\cos(ny),\qquad
 g(y)=\sqrt2\sum_{n\ge1}\varepsilon_n n^{-3/4}
       (\rho_n\cos(ny)+\sqrt{1-\rho_n^2}\sin(ny)).
$$
Both continuous shears have the same variance and spectral weights. Consequently the ensemble is balanced. The sum $E_u+E_b$ has mass $a_n+n^{-3/2}$ at radius $n>0$, where $a_n=8/(\pi^2n^2)$ for odd $n$, zero for even $n$. These are the square-wave masses by its sine series. Independence removes all cross terms between square and continuous waves. The signed residual mass is exactly
$$
 -a_n + \rho_n n^{-3/2}.
 \tag{10}
$$

Use the following three choices.

* With $\rho_n=0$ only the negative sheet term remains. The scaled shell limit is $-4/\pi^2$ times the integral of $w(s)/s^2$ by the odd-integer Riemann sum.
* With $\rho_n=-1/2$ the signed spectrum has a leading $-n^{-3/2}/2$ term.
* With $\rho_n=a_n n^{3/2}$ it vanishes at **every** radius, since $8/\pi^2<1$.

Every choice gives $J=-4/\pi$ by the two jumps of size two of opposite Elsasser sign, each at area-to-volume ratio $1/(2\pi)$. The threshold coefficient is therefore always $-4/\pi^2$ in (5), including the case of complete spectral cancellation. It is the *total* energy spectrum that is unchanged. The kinetic and magnetic spectra separately can differ.

## Bounded continuity away from the two jumps

Here is a sign choice and a direct check. Form $P_0=Q_0=1$ and
$$
 P_{j+1}=P_j+z^{2^j}Q_j,\qquad Q_{j+1}=P_j-z^{2^j}Q_j .
$$
Use the coefficients of $P_j$ on the block $2^j\le n<2^{j+1}$ in order. On the unit circle $|P_j|^2+|Q_j|^2=2^{j+1}$ by induction. Every prefix of either polynomial is a signed sum of shifted whole blocks of decreasing dyadic lengths, at most one of each length by the recursion. Thus prefix sums on the circle cost $O(2^{j/2})$. The same bound restricted to even or odd powers follows by using $z,-z$. In all three examples, on each parity the weights multiplying the signs have size and total variation $O(2^{-3j/4})$ on a block. In the last case this follows by monotonicity of $\rho_n$ and $\sqrt{1-\rho_n^2}$ on each parity and the product variation inequality.

Summation by parts bounds either trigonometric block by $O(2^{-j/4})$, and its derivative by $O(2^{3j/4})$ by inserting $n$ in the weights. Sum the derivative bounds times $r$ for $2^j\le1/r$ and twice the undifferentiated bounds above. The modulus is $O(r^{1/4})$. This proves uniform convergence, boundedness and the required off-sheet moment condition with $q=6,\gamma=1/2$.

The flux averages vanish by reflecting $e_x$ at fixed $e_y$. Thus this construction cannot decide which spectrum a driven strong cascade realizes. It shows why detecting identical jumps, even together with the whole total spectrum, leaves a serious ambiguity.
