# III. The endpoint energy of the averaged line

Orient positive spatial edges as usual, one real coordinate per edge. Use divergence equal to outward minus inward current. In the frame translated to either endpoint, on each fixed box the mean **signed** incidence of the paths of [II](2-lanes.md) eventually stabilizes. Indeed a fixed edge within a bounded forward distance of the endpoint is used only within a bounded initial or final number of steps, decided by finitely many low bits, since the layers advance $2k$ at stage $k$. The reversed reflection gives the same property at the far end. The limiting currents $j_+,j_-$ on separate copies of $\mathbb Z^3$ have divergence $+\delta_0,-\delta_0$ respectively. Both are square summable by (7). The two ends recede from each other in either direction around the torus.

Fix finite real circulations $k_+,k_-$ in these frames. We construct slice fields $F$ with
$$
 \|F-f\|_2\to0,\qquad
 \limsup b\|F(X_1)-F(X_0)\|_2^2
 \le c_F d\left(\|j_++k_+\|_{\ell^2}^2+\|j_-+k_-\|_{\ell^2}^2\right). \tag{9}
$$

## Correction and noise

Any finite circulation is a finite real sum of signed incidences of closed walks rooted at zero. For instance subtract fundamental cycles relative to a spanning tree of a connected finite box and use zero divergence on the residual tree. Connect cycles to the root by walks followed in reverse after the cycle. For each end form a matrix
$$
 L=I+\sum_\ell w_\ell(U_\ell-I)
$$
from those walks with their real coefficients, calling the right-end version $R$. Use the orientation of the full path, so the final walk starts and ends at its terminal vertex. Form the ambient function $G=L(\Phi) f(\Phi) R(\Phi)$ from [I](1-transfer.md), replacing every positive link by its noisy normalized matrix and reversing by adjoint. Define $F$ by noise expectation, using the **same** noise on all occurrences of each edge.

All the products are uniformly bounded for fixed corrections and bounded $m/b$. Every fixed loop at either end tends to $I$ in $L^2$ since it fills by finitely many elementary squares (commute unit steps and cancel opposite ones), and $D(1,1)=O(1/b)$. Noisy fixed words have the same limit by the uniform Lipschitz bound and normalization. Removing the corrections therefore costs $o(1)$ in $L^2$, after which the noise expectation is $f$ exactly. The correction words themselves need not be simple.

## Split the variance before differentiating

Fix a large dyadic $K$. Take two disjoint endpoint boxes of radius, say, $8K$, eventually containing all correction walks and all stages $k<K$. Use as inside noises those of edges entirely within these boxes. In (2) split total conditional variance into
* variance over the outside noises averaged over the inside noises,
* variance over the inside noises of the outside mean.

For the first term Gaussian Poincaré and the bound on noisy products give, after multiplication by $b$, limsup at most $C_{\rm corr}/K$ by (7). Indeed each derivative outside is bounded by a constant times $p_e$ with no factor depending on $K$. For the second term the outside mean simply replaces all outside factors by the true links, since within each path these edges occur at most once and correction words are inside. Apply Gaussian Poincaré over the inside noises only. We now calculate the limiting sum of squared derivatives of this mixed product with respect to the inside ambient matrix entries, with the $b^{-1/2}$ scaling already accounted for by (2).

At each fixed $K$ one may choose tree gauges in larger fixed endpoint neighborhoods. Every local link there converges in $L^2$ to $I$ by the same bounded filling argument. Extend the vertex gauge arbitrarily outside these sets. For each fixed configuration this is an orthogonal rotation of the noise variables and of input directions. It acts unitarily on the resulting line at the two ends. This change is frozen in taking the noise derivatives. No derivative of a configuration-dependent gauge is taken. The norm conclusions in (8) also persist under these rotations because all lines have common endpoints.

In these frames an inside factor tends to $I$, and its derivative tends to tangent projection, with a minus sign for a reversed link. Both convergences hold in $L^2$ by smoothness, boundedness and $a_b\to1$. For a path occurrence on a fixed left edge, all preceding factors are in a bounded neighborhood of the left end. We can therefore move the projected derivative to the far left at cost $o(1)$ in $L^2$ and replace all other noisy inside factors by the true links. To make this explicit, the bounded initial word before that occurrence and the link there both tend to identity. Replace the differentiated prefix by the signed projected direction times the original prefix through that link. The undifferentiated remainder has bounded operator norm. There are only finitely many affected positions at fixed $K$, uniformly over labels. At the right end apply this argument to the suffix.

For a tangent orthonormal basis $iH_a$ with $H_a$ traceless Hermitian and $\operatorname{Tr}(H_a H_c)=\delta_{ac}$, the derivative from the left paths is thus $iH_a$ times the mean line with the signed occurrence indicator. By (8) it equals $j_+(e)iH_a f+o_{L^2}(1)$. The derivative of the finite correction words adds $k_+(e)iH_a f+o_{L^2}(1)$ by the product rule. On the right the corresponding term is $(j_-(e)+k_-(e)) f iH_a$. Normal input directions give $o_{L^2}(1)$. The identity $\sum_a H_a^2=(8/3)I$ follows from conjugation invariance and trace. Summing over directions and using $\|f\|_2^2\to d$ gives exactly $c_F d$ times the two restricted sums of squares as the upper bound for the scaled second term. Let $K$ tend to infinity **after** the limsup. This proves (9).

## Optimize the currents

The minimum squared energy of an $\ell^2$ flow of unit divergence at zero on $\mathbb Z^3$ is $G(0)$ in the main statement. With gradient on an oriented edge taken as tail value minus head value, the Fourier multiplier for divergence times gradient is $l(u)=2\sum(1-\cos u_j)$. The gradient flow of the Green function has energy $\int 1/l$ in normalized measure, finite in dimension three, and divergence $\delta_0$. It is orthogonal to divergence-free flows by the pointwise Fourier decomposition. Reverse it for the other sign.

Finite circulations are dense in the square-summable divergence-free subspace. A field therein orthogonal to every finite circulation has zero sum on every finite cycle and hence is a gradient by integration along paths. Its potential is harmonic. Each translated first difference of that potential is harmonic in $\ell^2$ and therefore zero by Fourier transformation, since $l$ vanishes only at zero. Thus there is no nonzero orthogonal complement in the subspace. In (9) the infimum of the two energies together is $2G(0)$, approached with fixed finite corrections one at a time.

[IV. Matching limits](4-match.md)
