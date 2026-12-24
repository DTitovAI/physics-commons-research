# 3. If a charged level becomes slow on an SU(3) cube

This section gives a conditional classification. It applies at any positive integer stride on a spatial cube. All estimates are finite until a sequence is explicitly taken. Use the notation of [section 1](1-sectors.md) and measure energies first by the eigenvalues of $I-Q$. The character group is $\mathbb F_3^3$. Signed permutations imply three values $d_j$ of $d_\chi$ according to the Hamming weight $j=1,2,3$ of the charge. Put $d_0=0$.

**Conclusion.** If $D_*/g\to0$, eventually precisely 27 eigenvalues of $I-Q$, counting the vacuum and multiplicities, lie below $g/9$. There is one per character. They are $0$ once, $d_1$ six times, $d_2$ twelve times and $d_3$ eight times, with possible coincidences. Every subsequential limit of $(d_2/d_1,d_3/d_1)=(x,y)$ belongs to the triangle
$$
    y\ge 3/4,\qquad 3x\ge 2y,\qquad 3x\le 3+y . \tag{8}
$$
The same limits apply to ratios of physical energies $-\log(1-d_j)/(na)$. At fixed physical stride this covers a vanishing physical gap along any sequence with a positive neutral lower bound. It does not assert that this occurs. We will also identify the limiting finite-dimensional laws of a label process.

## At most one slow eigenvector per character

In any one character take a two-dimensional subspace with orthonormal basis $f,h$. For a uniform complex unit pair $(\alpha,\beta)$ the mean modulus of $u=\alpha f+\beta h$ at a point is $\tfrac23\sqrt{|f|^2+|h|^2}$, by rotation invariance and the uniform law of $|\alpha|^2$ on $[0,1]$ (normalize two independent complex Gaussians). Integrating and using Cauchy–Schwarz gives a choice with $\int |u|\le2\sqrt2/3$. Thus
$$
 \mathcal E(u)\ge\mathcal E(|u|)\ge g\operatorname{Var}_\pi |u|\ge g/9.
$$
This excludes two eigenvectors strictly below $g/9$. The argument works for every one-dimensional character, regardless of its order.

## Producing a common set of labels

Write $r_*=d_1/g$. By (2), $D_*/g\to0$ implies $r_*\to0$. Assume $r_*\le1/1024$. Choose normalized lowest vectors $f_i$ on the three axes. Their moduli obey
$$
 \|\,|f_i|-1\|_2^2\le2r_*.
$$
For each axis use the rotation and rounding in (3), choosing the rotation already in $f_i$. The result is an equivariant third root $U_i$ with $\|f_i-U_i\|_2^2\le18 r_*$. Write $U_i=\exp(2\pi i F_i/3)$ and $F=(F_1,F_2,F_3)$. The label vector is uniform on $\mathbb F_3^3$ by invariance under center translations.

For $\chi=(\chi_1,\chi_2,\chi_3)$ take exponents in $\{-1,0,1\}$. Write $U_\chi=\prod_i U_i^{\chi_i}$. For a nonzero character form $W_\chi$ by multiplying phases of the active $f_i$ or their conjugates, weighted by the smallest active modulus. Define the product as zero if that modulus vanishes. It is separately 1-Lipschitz, by the disk argument in section 1. If $j$ entries are active, the triangle inequality in the two-slice edge norm, followed by the ordinary $L^2$ triangle inequality, gives
$$
 \mathcal E(W_\chi)\le j^2 d_1,\qquad
 \|W_\chi-U_\chi\|_2\le j\sqrt{18r_*}.
$$
Also $\|W_\chi\|_2^2\ge1-2j\sqrt{2r_*}$ by bounding each loss $(1-|f_i|^2)_+$ in $L^1$. Hence
$$
 d_j\le\frac{j^2d_1}{1-2j\sqrt{2r_*}}\le13d_1<g/9.
$$
The low eigenvalue in this character is now simple. For its orthogonal projection $B_\chi$, the spectral cutoff at $g/9$ yields
$$
 \|(I-B_\chi)U_\chi\|_2
 \le j(3+\sqrt{18})\sqrt{r_*}\le22\sqrt{r_*}.
$$
For $\chi=0$ take the constant and vacuum projection. Consequently at **every** integer $l\ge0$,
$$
 0\le(1-d_j)^l-\langle U_\chi,Q^l U_\chi\rangle\le 484 r_*,
 \qquad
 \|Q^l U_\chi-(1-d_j)^l U_\chi\|_2\le22\sqrt{r_*}. \tag{9}
$$
This is control of one compatible character system. Choosing independent phases for the lowest vectors in all 26 sectors would not by itself give a group of labels.

## A finite bound and its limit

For a stationary trajectory of $Q$ the scalar product in (9) is the Fourier transform of the displacement $F(X_l)-F(X_0)$. Its inverse Fourier transform is a probability. For a nonzero displacement of weight $h$, put
$$
 S_h=\sum_{j=1}^3 [z^j]\,(1+2z)^{3-h}(1-z)^h\,d_j .
$$
Indeed a zero coordinate gives the two nontrivial phases both equal to 1, while on a nonzero coordinate they sum to $-1$. For any $l\ge1$ use $0\le(1-d)^l-1+ld\le l^2d^2/2$ and (9) in Fourier inversion. The constant Fourier term for that displacement vanishes after summation over all characters. It follows that
$$
 S_h\le 26\left(\frac{484 r_*}{l}+\frac{169}{2}l d_1^2\right). \tag{10}
$$
Taking $l=\lceil\sqrt{r_*}/d_1\rceil$ makes the right side $O(d_1\sqrt{r_*})$, since $d_1\le r_*$. The three sums $S_1,S_2,S_3$ are respectively
$$
        3d_1-4d_3,\qquad -3d_2+2d_3,\qquad -3d_1+3d_2-d_3.
$$
Division by $d_1$ proves (8). The limits for log energies follow from $d_j\to0$ and $-\log(1-d_j)\sim d_j$. In particular every charged energy vanishes on the same scale, with $1/2\le x\le2$ and $3/4\le y\le3$ in the limit.

## Limiting dynamics and sharpness for the abstract class

Take a subsequence with those limiting ratios. Set $s_0=0,s_1=1,s_2=x,s_3=y$. At each nonzero displacement $v$ of weight $h$ put
$$
 q(v)=-\frac1{27}\sum_{j=1}^3 [z^j]\,(1+2z)^{3-h}(1-z)^h s_j.
$$
These rates are nonnegative by (8). The translation-invariant continuous-time chain with generator $\sum_{v\ne0} q(v)(f(u+v)-f(u))$ has exponents $s_j$ by Fourier inversion. The diagonal coefficient is fixed by $s_0=0$.

Started from the stationary law, the labels at steps $\lfloor t/d_1\rfloor$ converge in finite-dimensional distributions to that chain started uniformly. To prove this, test a product of characters at finitely many increasing times. Condition backward from the last observation. By (9), replacing a conditional evolution over a step difference $l$ by multiplication by $(1-d_j)^l$ on the current character costs at most $22\sqrt{r_*}$ in $L^2$. Multiplication by an earlier character is an isometry and adds the charges exactly. Markov evolution is contractive. Thus the error is at most $22\sqrt{r_*}$ per interval. Each scalar tends to $\exp(-s_j\Delta t)$. The final integral is that of a uniform character. These products determine all the finite-dimensional laws. No assertion of path-space convergence is needed.

Conversely any point in (8) defines the rates just given. All nontrivial exponents are strictly positive, hence the chain is irreducible. Its time-$\epsilon$ kernel times an independent symmetric two-state kernel with second eigenvalue $1/2$ gives a strictly positive, injective reversible transfer. It has the required signed permutations and a free center action, with neutral gap $1/2$ and deficits $1-e^{-\epsilon s_j}$ at the bottom of each charged sector. Taking $\epsilon\downarrow0$ realizes every point of the triangle, including its boundary, in this abstract class. No Wilson realization of the whole triangle is inferred.

[Next, center twists at fixed lattice size](4-twists.md)
