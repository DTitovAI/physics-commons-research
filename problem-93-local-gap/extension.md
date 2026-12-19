# Any fixed number of independently detected extra helpers

The argument of [the main theorem](proof.md) gives a consequence beyond the three-helper problem. Fix an integer $k\ge0$ and add $k$ spectator single photons to the two core ancillas, all detected in distinct prescribed modes. Keep the same logical model and permit arbitrary additional vacuum ports. Define the family by the same rotated core and two idle data rails, with $I_k$ in the spectator sector. Replace $d_S$ by $\sum_{j=1}^k d_{S_j}$ in the phase condition. The exact same gap
$\alpha\le p-p\delta^2/8$ holds locally for this fixed $k$. No uniform neighborhood size as $k$ varies is asserted.

Indeed, use the same amplitude tests with a single photon at each additional input and output. The normal matrix in the unrotated frame becomes $G_6\oplus I_k$. The diagonal phases can still be set to zero using the family. Every individual off-diagonal mixing involving a spectator has zero first derivative by photon counts. All remaining first-order tests are unchanged. The nearest-point argument therefore restricts a possible unit Frobenius norm limiting tangent to
$$
 X=\begin{pmatrix}0&Z\\-Z^*&H\end{pmatrix},
 \qquad H^*=-H,\qquad H_{ii}=0.
$$
For $k=0$ this is impossible. For $k\ge1$, the two off-block insertions in a permanent have to balance the counts at each spectator separately. They either exchange the same spectator with the six-mode sector, or exchange two different spectators with each other. The first contribution is $-p\,\mathrm{tr}(Z^*G_6Z)$ by the column replacement argument. The second is $p\sum_{i<j} H_{ij}H_{ji}=-p\|H\|_F^2/2$. This gives the upper limit for $(\alpha-p)/\delta^2$
$$
 -\tfrac{3p}{2}\mathrm{tr}(Z^*G_6Z)-\tfrac p2\|Z\|_F^2-p\|H\|_F^2
 \le -p/4
$$
since $2\|Z\|_F^2+\|H\|_F^2=1$. A single global normalizing phase may be imposed on any occupied detector row. The proof requires a single specified outcome with separate detections. It makes no assertion about other patterns or changes far from this family.
