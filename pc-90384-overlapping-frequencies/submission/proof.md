# Overlapping frequencies reduce the energy cost of exact homodyne partners

Denis Titov · Independent researcher · [PC-90384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90384)

## 1. Result and scope

Use the oscillator convention of the question. Write $X_v=v_1Q+v_2P$, $Q=x$, $P=-i\partial_x$, $E(h)=\|Qh\|^2+\|Ph\|^2$. A family of partners is orthonormal and has identical full $X_v$ laws for all the prescribed lines. Rescaling a representative just rescales the outcome. Put
$$
 b=4q+r\ge1,\quad 0\le r<4,\qquad J=49^q D_r,\qquad (D_0,D_1,D_2,D_3)=(1,3,9,19).
$$

**Theorem.** For any four distinct lines, let $\mu_1\le\mu_2$ be the two smallest of the six absolute angle sines, including ties. There are $2^b$ Schwartz partners, paired by reflection, each with
$$
 E < 2628\pi\max\{J/\mu_1,J^2/\mu_2\}.                     \tag{1}
$$
For fixed lines this is $O(7^b)$ in place of the $O(9^b)$ bound of the balanced construction. For $b=4q$ the two terms of the earlier upper bound decrease by factors $(49/81)^q$ and $(49/81)^{2q}$ respectively, in the sense of new divided by old. In particular, for fixed angles the new upper estimate eventually beats even the **lower** bound in [Zhang and Cui #3556, §1](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556) for their balanced rows. Their lower bound for arbitrary separated packets still applies with the actual packet count.

More generally choose $m\ge2$ distinct old lines represented by nonzero $p_i$ in a common lattice of area one, and any different extra line with unit representative $z$. Set
$$
 H=\max_i|p_i|^2,\qquad \nu=\min_i |\det(z,p_i)|/|p_i|,\qquad
 B^2=\max\{J^2 H,J/\nu\}.
$$
The per-state upper bound is $146\pi m^2 B^2$. One may minimize $H$ over the representations. The angular class remains that of [#3518](https://github.com/OpenRSI-Foundation/physics-commons/issues/3518). This is a partial result on the energy and multiplicity of exact partners. It leaves the finite-energy existence question for arbitrary finite lists in [Fang and Hou §5.4](https://arxiv.org/abs/2612.01046) open.

The new ingredient is a finite family of trigonometric polynomials. Its four-factor integer frequency span is optimal in the precise model of §3. The angle estimates use [Yu and Qian #3535](https://github.com/OpenRSI-Foundation/physics-commons/issues/3535) and [Zhang and Cui #3556, §§2–6](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556). Details are included to check the effect of the overlaps.

## 2. A block of sixteen rows in forty-nine slots

For $d=1,2$ and $\sigma\in\{-1,1\}^d$, define
$$
 L_\sigma(x)=\prod_{j=0}^{d-1}\big(1/\sqrt2+i\sigma_j\cos(3^jx)\big).
$$
The one-digit coefficients at $-1,0,1$ are $(i\sigma_j/2,1/\sqrt2,i\sigma_j/2)$. These two vectors are orthonormal and have the same entrywise magnitudes. Balanced ternary gives a bijection to the frequencies from $-(3^d-1)/2$ to $(3^d-1)/2$. Consequently the coefficients $a_{\sigma,k}$ form orthonormal rows with common magnitudes. Every $a_{\sigma,k}$ lies in $i^k\mathbb R$ since the weights are odd. Also $a_{\sigma,-k}=a_{\sigma,k}$.

Take a two-digit first factor and an $e$-digit second factor, $e=1$ or 2. Form
$$
 P_{\sigma,\tau}(x)=L_\sigma(x)L_\tau(5x+\pi/2).
$$
The pointwise modulus is independent of both signs. Each frequency $n$ has contributions
$$
       a_{\sigma,A}a_{\tau,D}i^D,\qquad
       n=A+5D,\quad |A|\le4,\quad |D|\le(3^e-1)/2.
$$
There are at most two, since $A$ ranges over nine consecutive integers. If two occur their $D$ values are consecutive. Each contribution lies in $i^{n+D}\mathbb R$, so the squared absolute values add with zero cross term. All integers in the full centered range occur, giving 19 or 49 nonzero coefficients of sign-independent magnitudes. Their squared magnitudes form the probability law of the sum of independent symmetric digits of weights $1,3,5$ or $1,3,5,15$, each digit having probabilities $1/4,1/2,1/4$.

**Different rows.** The preceding pointwise check alone would not imply row orthogonality. Use the constant coefficient of $P_{\sigma,\tau}\overline{P_{\sigma',\tau'}}$. Both unshifted products $L_\sigma\overline{L_{\sigma'}}$ and $L_\tau\overline{L_{\tau'}}$ are even, hence have equal Fourier coefficients at opposite indices, including for complex coefficients. The first has bandwidth eight. Only the indices $0,\pm1$ of the second can contribute after the substitution. Its two nonzero-index contributions cancel because their phase factors are $i$ and $-i$. The remaining constant coefficient is $\delta_{\sigma,\sigma'}\delta_{\tau,\tau'}$.

Take $q$ sixteen-row blocks at arguments $49^j x$ for $0\le j<q$ and one remaining block at $49^q x$. For $r=3$ use the nineteen-slot block, for $r=1,2$ use $L_\sigma(x+\pi/2)$ at the scaled argument, and for zero use 1. Balanced mixed-radix expansion is unique by reduction modulo each successive odd radix. Thus multiplication tensors the rows, yielding $2^b$ orthonormal coefficient vectors $c_{\omega,n}$ with common squared magnitudes $w_n>0$ on $|n|\le(J-1)/2$, symmetric about zero. Write $P_\omega$ for the resulting polynomials. Each pointwise modulus is the same across rows. Under $x\mapsto -x$ every shifted cosine changes sign and the unshifted ones are unchanged. This permutes the rows without fixed points.
## 3. Why a shorter four-factor integer span fails

Consider **all** sixteen signs in
$$
 \prod_{j=1}^{4}(1/\sqrt2+i\sigma_j\cos(k_j x+\phi_j))
$$
with positive integer $k_j$ and arbitrary real phases. Require orthonormal rows and sign-independent coefficient magnitudes. The occupied span, counting endpoints and any holes, is exactly $1+2\sum k_j$ by the unique extreme terms. We prove it is at least 49.

Use normalized circle integration and write $c_j=\cos(k_j x+\phi_j)$. The normalized Walsh transform in the four signs gives the sixteen orthonormal functions $i^{|S|}\prod_{j\in S}\sqrt2\,c_j$ (expand the product). Consequently for every nonempty $S$,
$$
 \int\prod_{j\in S}c_j=0,\qquad
 \int\prod_{j\in S}\cos(2k_jx+2\phi_j)=0 .                  \tag{2}
$$
The second assertion follows by expanding $\int\prod_{j\in S}(1+\cos(2k_jx+2\phi_j))=1$ and induction.

All subset sums of the weights must differ. Otherwise choose a nonempty inclusion-minimal support for a signed zero sum with coefficients $\pm1$. On that support the signs are unique up to global reversal, since subtracting two other sign patterns and dividing by two would give a smaller relation. For $\theta$ the corresponding signed phase sum, (2) forces $\cos\theta=\cos(2\theta)=0$, an impossibility.

For each fixed $n$ the digit strings $v\in\{-1,0,1\}^4$ with $k\cdot v=n$ therefore have different supports. Indeed two with the same support could be subtracted and halved. Each contributes a nonzero complex number times the sign character of its support. Exactly three strings are impossible at any frequency. Their three pairwise products of characters are distinct and nonconstant, so constancy of the squared magnitude makes the coefficients pairwise orthogonal in the real plane. For exactly two strings it likewise forces real orthogonality.

Here is the full small enumeration for $\sum k_j<24$. Sort the distinct weights and use this reproducible loop, also implemented in [check.py](../check.py).

    for k in increasing 4-subsets of {1,...,23}:
        if sum(k) >= 24: continue
        if number of distinct subset sums < 16: continue
        count[n] = number of ternary strings v with dot(k,v) == n
        if 3 occurs among the counts: continue
        output k

There are 61 lists after the subset-sum test, 59 excluded by a count of three and two remaining. In the following cases subscripts denote **weights**.

* For $(1,2,5,15)$ frequency 1 has the terms from $1$ and $2-1$. Their support sizes differ by one. Real orthogonality forces $\sin(\phi_2-2\phi_1)=0$. But orthogonality of the subsets $\{1\}$ and $\{1,2\}$ gives $\int c_1^2 c_2=0$, forcing $\cos(\phi_2-2\phi_1)=0$.
* For $(1,3,5,14)$ frequency 9 comes from $1+3+5$ and $14-5$. Thus $\sin(\phi_{14}-2\phi_5-\phi_3-\phi_1)=0$. Orthogonality of $\{5\}$ and the full set gives $\int c_5^2 c_1 c_3 c_{14}=0$. The only signed match to 14 uses $10+3+1$, so the cosine of the same argument vanishes.

These contradictions prove the span assertion. It gives no lower bound of 49 for unrestricted coefficient designs or real offsets.

## 4. Transfer to quadratures

The following packet estimate restates the construction of [#3556, §§4–5](https://github.com/OpenRSI-Foundation/physics-commons/issues/3556) with an arbitrary odd packet count $J\ge3$. Let $\ell=\sqrt{2\pi}$ and $W_v=e^{i\ell X_v}$. We need an even Schwartz unit vector $h$ and a step $t\le B/J$ for which the packets $h_n=W_{ntz}h$ have disjoint full readings on every old line.

Put $T=B/J$, $D_i=|\det(z,p_i)|$, $e_i=|p_i|/(8mB)$. For $t$ uniform on $[T/2,T]$ and $1\le k<J$ the variable $ktD_i$ ranges uniformly over $[A/2,A]$ with $A=kTD_i\ge |p_i|/B=8me_i$. Zero cannot be within $e_i$, and the probability of approaching a positive integer that closely is at most $4e_i(1+e_i/A)<5e_i$. As $e_i\le1/(8mJ)$ a union bound gives a step avoiding all these returns.

Take a positively oriented basis $a,c$ of the lattice with $|a|\le\sqrt H$, $|c|<2\sqrt H$. A shortest vector $a$ is primitive and extends to a basis. Reduce the parallel component of $c$ to at most $|a|/2$ in absolute value. Its normal component has length $1/|a|\le\sqrt H$ by taking a determinant with a representative independent of $a$. Put $S=[a\ c]^{-1}$ and use $U^*X_vU=X_{Sv}$, implemented by rotations and a reciprocal dilation via singular value decomposition. These unitaries preserve parity and Schwartz space.

On the centered cell $y=(s,u)$ use the unitary Zak transform
$$
 (Zg)(s,u)=\sqrt\ell\sum_{k\in\mathbb Z} g(\ell(s+k))e^{-2\pi iku}.
$$
Take $\rho=1/(24mB)$, a real even smooth unit $G$ compactly supported in $(-\rho,\rho)^2$, $F(y)=G(S^t y)$ and $h=UZ^{-1}F$. The support stays inside the cell because $2\sqrt{2H}\rho<1/2$. Fourier inversion with integration by parts gives an even Schwartz vector. In particular $W_{Sp_i}$ becomes multiplication by a constant sign times $\exp(2\pi i(Sp_i)\cdot y)$, as follows by substitution in the Zak series. The modular half-width in turns is at most $\sqrt2|p_i|\rho<e_i/2$. The Weyl commutator shifts the centers by $-nt\det(p_i,z)$, so the arcs are disjoint. Taking preimages under the exponential recovers disjoint full supports. It follows that the packets are orthonormal.

For the energy calculation the Zak coordinates of $(Q,P)^t$ are $\ell s e_1+(i/\ell)J_0\nabla_y$ with $J_0(x_1,x_2)=(x_2,-x_1)$. Transformation by $S^t$ and the identity $S^tJ_0S=J_0$ give
$$
 E(h)=2\pi |c|^2\|s F\|^2+\|\nabla G\|^2/(2\pi).
$$
The first term is below $2\pi H$. By smooth even approximation in $H^1_0$ to the first Dirichlet cosine product on the square, the second can be arbitrarily close to $\pi/(4\rho^2)=144\pi m^2 B^2$.

Now set $f_\omega=\sum_n c_{\omega,n}h_n=P_\omega(\ell tX_z)h$. The packet calculation and §2 prove orthonormality. On each old line the common density is the sum of the packet densities with weights $w_n$. On the extra line equality follows from the common pointwise multiplier modulus. Parity of $h$ gives the reflection pairing. In any one old reading the oscillator form has zero cross terms between packets by separation and rotation invariance. Each displacement adds $2\pi n^2t^2$ to the energy by evenness and the Weyl formula. Thus the added term in the average is at most $\pi B^2/2$ by $|n|\le J/2$. This proves the stated general upper bound.

For four lines designate an endpoint of a closest pair as the extra line. Write $d_{ij}$ for the absolute angle sines on the remaining triple and $\alpha$ for their minimum, so $\nu=\mu_1$ and $\alpha\ge\mu_2$. Choose lengths $|p_i|^2=d_{jk}/(d_{ij}d_{ik})$ for distinct indices. All pair determinants have magnitude one, so a pair gives a lattice basis and the third lies in it. The sine addition inequality gives $H\le2/\alpha$. Substitution with $m=3$ proves (1).
