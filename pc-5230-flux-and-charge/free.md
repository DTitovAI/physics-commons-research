# A finite-size obstruction for the entire scalar free band

Let a translation-invariant, number-conserving quadratic ring have one spinless orbital per site and hopping range $R$, with $L>2R$. Write its possibly complex symbol as $p(k)=\sum_{m=-R}^{R}a_m e^{imk}$. Allow a flux-independent scalar offset $c_L$ in the fixed-number space. Put

$$
 n=\min(N,L-N),\quad h=2\pi/L,\qquad
 A_j=\sum_{m\ne0}|a_m|\,|m|^j\quad(j=1,2).
$$

**Theorem.** If $n>R$, then at any reference with nonzero winding the minimum spectral distance over the twists satisfies

$$
 \delta_L\ \le\ \max\{h A_1,\ 2 R h A_1+n h^2 A_2/4\}.
$$

In particular there is no uniform spectral point gap with nonzero winding at fixed positive particle and hole densities for bounded fixed-range hopping. This includes size-dependent choices of the reference and bounded hopping coefficients. No assertion about a singular-value gap is needed.

## 1. Follow every branch through a complete momentum revolution

Spread the twist by a unitary diagonal site phase. Up to reversal of the flux convention the one-particle energies are $p(jh+\phi/L)$. The matrix is diagonal in Fourier modes even when it is non-Hermitian. The energies in the $N$-particle sector are therefore

$$
 B_S(t)=c_L+\sum_{j\in S}p(jh+t),\qquad |S|=N,\qquad t=\phi/L.
$$

During one flux turn the labels may permute. Follow **$L$ turns** so that every branch closes, $0\le t\le2\pi$. The spectral avoidance distance on that interval is the same $\delta_L$, since translation of the momentum indices by one permutes the subsets. If $\delta_L>h A_1$, subsets differing by a swap of an occupied site with a vacant adjacent momentum have homotopic loops about $E_L$. Their difference has modulus at most $h A_1$ for all $t$, so use straight interpolation. Such swaps connect all subsets, even just along a path, by packing particles successively to the left. Thus all branch indices equal one common integer $k$. Multiplication of the factors of the determinant gives

$$
 L W_L=\binom LN k
$$

up to the overall flux convention. The free problem has now reduced to finding **one** branch of small diameter.

## 2. A balanced occupation for every size, including coprime sizes

Take the angles $\alpha_j=2\pi j/n$, $0\le j<n$. For each choose the two grid points $\beta_j,\beta_j+h$ with $\beta_j=h\lfloor\alpha_j/h\rfloor$. These pairs are disjoint even cyclically because $n\le L/2$. Choose the linear interpolation parameter $t_j=(\alpha_j-\beta_j)/h$. For each $1\le m\le R$ the sum of the interpolated exponentials

$$
 \sum_j [(1-t_j)e^{im\beta_j}+t_j e^{im(\beta_j+h)}]
$$

has modulus at most $n m^2 h^2/8$. Indeed the exact sum at the $\alpha_j$ is zero since $m<n$. At each point Taylor expansion about $\alpha_j$ cancels the first derivative and leaves error at most $m^2h^2 t_j(1-t_j)/2$.

Keep these $R$ complex sums fixed and the parameters in $[0,1]$. Whenever more than $2R$ parameters are strictly interior, there is a nonzero real null vector on just these coordinates for the moment map. Move along it until a further coordinate meets an endpoint. Repeating leaves at most $2R$ fractional parameters. Round them to the nearer endpoint. Each changes mode $m$ by at most $mh/2$. The resulting set $T$ of $n$ sites thus satisfies

$$
 \left|\sum_{j\in T}e^{imjh}\right|\le R |m| h+n m^2 h^2/8,\qquad 1\le|m|\le R.
$$

The negative modes follow by conjugation of the grid sums, independently of the hopping amplitudes. Use $T$ as the occupied set if $N=n$ and otherwise as the holes. The full grid has zero sum in every relevant nonconstant mode, so the bound holds in either case.

## 3. Finish

For the balanced choice, the whole loop lies in the disk of radius $b=R h A_1+n h^2 A_2/8$ about $c_L+N a_0$. If $k\ne0$ the reference must be in that disk and hence $\delta_L\le 2b$. This proves the claim, including the case in which the adjacent-swap test failed. In some sizes the regular polygon lies exactly on the grid, making the balanced branch constant. Then $\delta_L\le h A_1$ already suffices as an upper bound.

The proof does not apply to an interacting spectrum without additive momentum labels, or to a bound on the point gap of the one-particle problem alone. Small clusters and a fixed particle number at most the hopping range are also outside the stated obstruction.
