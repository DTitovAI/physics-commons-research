# Removing the lowest dipole from the production in a moment test

This completes the [mode theorem](proof.md). Use the same volume normalization and take a hypothetical mode with $R\le5.30$, $\|B\|_2=1$, $\gamma=\alpha+i\beta$, $\alpha\ge0$. Thus $p=18.52$ satisfies $X^2+4.5T<p$ and $|\beta|<25$.

## 1. A vector identity

For each constant real vector $e$ test with $Y_e=(1-r^2)e$. It vanishes on the boundary, and
$$
 \operatorname{curl} Y_e=2W_e,\qquad W_e=e\times x,\qquad
 \operatorname{curl}\operatorname{curl}Y_e=4e .
$$
The solenoidal condition on the test is unnecessary. Testing an equation restricted to solenoidal fields gives the same answer by removing a gradient with zero Dirichlet potential. For a Maxwell mode $B_i$ of wavenumber $k_i$, integration by parts twice gives $k_i^2\langle Y_e,B_i\rangle=4\langle e,B_i\rangle$. Here $B_i$ denotes the actual component, including its coefficient. Write $b_i=\int B_i\,dx/V$. We obtain, by testing along the three axes,
$$
 \sum_i (1+\gamma/k_i^2)b_i=G(B)/2,\qquad
 e\cdot G(B)=\int u\cdot (B\times W_e)\,dx/V. \tag{6}
$$
Only poloidal dipoles have nonzero averages, by (4) and the degree one solid harmonics, whose normalized gradients are constant orthonormal vectors. Choose the first three poloidal dipoles so that their mean map is $m_1 I$ and let $c=c_1+ic_2\in\mathbb C^3$ be their coefficients. Denote this field by $L(c)$ and its wavenumber by $k_*$. It is equivariant under rotations, either by the formula in §2 of the proof or by the invertible mean map.

For any solenoidal field $H$,
$$
 \operatorname{curl}(H\times W_e)=(W_e\cdot\nabla)H-e\times H=:\mathcal J_e H .
$$
This is the infinitesimal rotation up to sign. For a real vector $a$, $\mathcal J_a L(a)=0$ by axial symmetry. A curl-free field in the ball is a gradient and pairs to zero with $u$. Consequently
$$
 \Re(\bar c\cdot G(L(c)))= c_1\cdot G(L(c_1))+c_2\cdot G(L(c_2))=0. \tag{7}
$$
This cancellation does not require the two real vectors to share an axis.

## 2. Bounds on the remainder

Split the remaining field into $H_1$ (all higher radial poloidal dipoles) and $H_2$ (all other sectors). Write
$$
 d^2=\sum_{i\in H_1}(k_i^2-p)\|B_i\|_2^2,\qquad
 b^2=\sum_{i\in H_2}(a_i-p)\|B_i\|_2^2,
$$
where $a_i=19.95$ for poloidal degree 2 and $a_i=k_i^2$ otherwise. The trace bound (5) applies to the whole poloidal degree 2 block within any field, since the surface harmonics of different degrees are orthogonal. Discarding the entire degree 1 trace penalty gives
$$
 d^2+b^2<(p-7.52)|c|^2 . \tag{8}
$$
In particular $c\ne0$.

Divide (6) by $1+\alpha/k_*^2$, take the real part of the scalar product with $\bar c$, and divide by $|c|$. The leading term is $m_1|c|$. The magnitude of the higher mean term is bounded by $D_1d$, where
$$
 D_1^2=\frac{0.28}{36-p}\left(1+\frac{25^2}{36^2}\right).
$$
Indeed each of the three orthogonal families of higher dipoles has squared mean-functional norm at most $1-m_1^2$. For each of its modes the modulus of $(1+\gamma/k_i^2)/(1+\alpha/k_*^2)$ is at most $\sqrt{1+(25/36)^2}$.

We next show
$$
 \left|\Re(\bar c\cdot G(H_1+H_2))\right|
       \le |c| R\sqrt{g d^2+Q b^2},\qquad
 g=\frac1{36^2(36-p)},\quad
 Q=\frac4{14.97(5.75)^2(19.95-p)}. \tag{9}
$$
It suffices to bound the real functional $e\cdot G$ for a real field with the leading dipole removed, for any unit $e$. Apply this to the real and imaginary fields with axes $c_j/|c_j|$ when nonzero and sum by Cauchy–Schwarz. All norms in (8)–(9) add in squares under this splitting.

Group modes by degree, family and radial index, keeping all angular orders together. On such a block $\mathcal J_e$ preserves the block and has norm at most $l$. This follows by taking $e$ as polar axis and using the orders $-l,\ldots,l$ of the scalar harmonics, since the vector constructions commute with rotations. For a component $H$ in that block the field
$$
 A_H=k^{-2}\operatorname{curl}\mathcal J_e H
$$
has curl $\mathcal J_e H$, hence gives exactly the same pairing with $u$ as $H\times W_e$. Its norm is at most $l\|H\|_2/k$. Alternatively integrate this curl against $u$ to get $\langle\operatorname{curl}u,\mathcal J_e H/k^2\rangle$.

For the poloidal quadrupoles use the first pairing. The $A_H$ are orthogonal across radial indices and are toroidal fields of degree 2. Let $u_2$ be the orthogonal projection at each radius of $u$ onto the degree 2 toroidal angular subspace. This projection preserves zero boundary values and has zero divergence. For orthogonality in the gradient norm, observe that the radial derivative commutes with the angular projection, and each Cartesian component of $n\times\nabla_S Y$ belongs to scalar degree 2, so integration by parts on the sphere gives the angular orthogonality too. This argument extends by density. In particular
$$
 \|u_2\|_2\le\|\nabla u_2\|_2/5.75,\qquad
 \|\nabla u_2\|_2^2+\|\operatorname{curl}(u-u_2)\|_2^2=R^2.
$$
The first inequality is scalar Dirichlet Poincaré in degree 2. All other blocks have $A_H$ orthogonal to $u_2$ by the toroidal/poloidal decomposition, so for them use the second pairing with $\operatorname{curl}(u-u_2)$. Cauchy–Schwarz over these two velocity norms gives a squared cost, apart from $R^2$, of at most
$$
 \sum_{\text{poloidal }l=2}\frac{4\|H\|_2^2}{(5.75)^2 k^2}
 +\sum_{\text{others}}\frac{l^2\|H\|_2^2}{k^4} .
$$
The expressions first hold for finite sums and pass to the limit by $L^2$ continuity. The first sum is covered by $Q$. For higher dipoles the corresponding ratio is at most $g$. For toroidal degrees 1 and 2 use $k^2>20,33$, respectively. For degree 3 use $k^2>24$. For degree at least 4 use $l^2\le k^2$ and $k^2>28.97$. In each of these remaining cases $l^2/[k^4(k^2-p)]<Q$. This proves (9).

## 3. Contradiction

By (6)–(9), using $1+\alpha/k_*^2\ge1$ on the production side,
$$
 m_1 |c|\le D_1 d+\frac R2\sqrt{g d^2+Q b^2}
 \le\sqrt{\frac{D_1^2}{1-g/Q}+\frac{R^2Q}4}\ \sqrt{d^2+b^2}.
$$
The second step pairs $\sqrt{1-g/Q}\,d$ and $\sqrt{(g/Q)d^2+b^2}$ with their two coefficients. This keeps the higher dipoles in both terms without counting their cost twice. Thus
$$
 0.72<m_1^2<
 (p-7.52)\left(\frac{D_1^2}{1-g/Q}+\frac{(5.30)^2 Q}{4}\right)<0.700,
$$
which is impossible. All numerical inequalities use rational enclosures in [bounds.py](bounds.py). The argument excludes nondecaying normal modes. It does not exclude transient amplification between the energy threshold and the mode threshold.
