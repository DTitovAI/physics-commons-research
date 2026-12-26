# The exact small-noise dichotomy for the other qutrit residue class

## Scope

The infinitude asked for in PC-2106 already follows from S. Prakash and M. Zurel, [Applications of invariant theory for CSS codes](https://arxiv.org/abs/2612.22713), §4, Theorem 2 and its application to quadratic residue codes of length $11\bmod 12$. We claim no priority for that answer. We study the complementary Hermitian family $p\equiv5\bmod12$. The protocol and normalization are those of M. Zurel, S. Jana and N. de Silva, [High-threshold magic state distillation with quantum quadratic residue codes](https://arxiv.org/abs/2603.18560), equation (120) and Appendix C, Table 5. See also S. Prakash and R. Singhal, [A search for high-threshold qutrit magic state distillation routines](https://arxiv.org/abs/2408.00436) for the parity approach.

## Statement

Let $p$ be prime, $p\equiv5\bmod12$, $n=p+1$, $\omega=e^{2\pi i/3}$, and $\chi$ the quadratic character modulo $p$, extended by zero. On $I=\{\infty\}\cup\mathbb F_p$ use the symmetric matrix $Q$ with zero diagonal, $Q_{\infty j}=Q_{j\infty}=1$ for finite $j$, and $Q_{jk}=\chi(j-k)$ for finite indices. Define
$$
L(J)=\sum_{s\in\{\pm1\}^J}\left(\prod_{j\in J}s_j\right)
 \omega^{\sum_{\{j,k\}\subset J}Q_{jk}s_js_k},
\qquad Z=L(I),\quad T=L(\mathbb F_p^\times).
$$
The exponent sums over unordered distinct pairs.

**Theorem.** $Z=i\sqrt3\,b$ for a nonzero integer $b$, and $T$ is an integer. Success at zero noise is strictly positive. The derivative of the output noise at zero is
$$
\lambda=2p(T/b)^2 .
$$
Equality $\lambda=1$ is impossible. The threshold is positive exactly when $2pT^2<b^2$. If $T=0$ the output noise is $O(\epsilon^3)$. If $(p-1)/4$ is a positive power of an odd prime, $T\ne0$, so the linear term cannot be suppressed, even when the one-step map improves fidelity.

These are individual tests and a family obstruction. They do not decide infinitude of improving primes in this complementary class.

## 1. Identification of the code

Put $A=Q|_{\mathbb F_p}$. Over the integers $A\mathbf1=0$ and $A^2=pI_p-J_p$, where $J_p$ is all ones. Indeed the diagonal sum is $p-1$ and for distinct $j,k$ the ratio $(x-j)/(x-k)$ runs over the field except $1$ as $x\ne k$ varies. Its character gives the off-diagonal sum $-1$ since $\chi(-1)=1$. Thus $Q^2=pI_n$, which reduces to $-I_n$ over $\mathbb F_3$.

Use the normalized graph vector
$$
|G\rangle=3^{-n/2}\sum_{x\in\mathbb F_3^I}
 \omega^{x^{\mathsf T}Qx/2}|x\rangle
$$
where division in the exponent is ternary. With $X|j\rangle=|j+1\rangle$, $Z_0|j\rangle=\omega^j|j\rangle$ and $D(a,b')=\omega^{ab'/2}X^a Z_0^{b'}$, direct translation of the summation shows that its stabilizing displacements are $(a,Qa)$ with eigenvalue one. They form a group of size $3^n$ whose average is $|G\rangle\langle G|$. On tracing out $\infty$, only $a_\infty=0$ and $\sum_{j\text{ finite}}a_j=0$ contribute. Hence the reduced state is $\Pi/3$ with $\Pi$ the projector for the $3^{p-1}$ displacements $(a,Aa)$ of zero-sum finite $a$.

To check it is the specified code, identify these displacements with $a+\iota Aa$ over $\mathbb F_9$, $\iota^2=-1$. Evaluation at 1 is zero. At $\zeta^r$, $r\ne0$, in a splitting field over $\mathbb F_9$, the corresponding polynomial evaluates to
$$
(1+\iota\chi(r)G_0)\sum_j a_j\zeta^{rj},
\qquad G_0=\sum_j\chi(j)\zeta^j .
$$
The convolution identity for $A^2$ gives $G_0^2=-1$ in this field. Choose the primitive root so that the vanishing half is the squares. Switching halves permutes the coordinates by multiplication by a nonsquare and preserves the protocol. The cyclic code with these roots has size $9^{(p-1)/2}$ since the roots are stable under ninth powers and distinct. Inclusion and size give equality.

## 2. Parity and success

Let $P|x\rangle=|-x\rangle$. Its odd line is $S=(|1\rangle-|2\rangle)/\sqrt2$ and the input is
$$
\rho=(1/2-\epsilon/6)I-(1-\epsilon)P/2.
$$
Since $\mathrm{Tr}(PD)=1$ for every displacement and $\mathrm{Tr}(D)=3$ only for the identity and zero otherwise, $\mathrm{Tr}(\rho D)$ is 1 at identity and $(\epsilon-1)/2$ elsewhere. Similarly $\mathrm{Tr}(\rho P D)$ takes the values $3x$ and $3y$ with the card's $x=(4\epsilon-3)/9$ and $y=(3-\epsilon)/18$. Thus $\mathrm{Tr}(\Pi\rho^{\otimes p})$ is precisely the specified success probability and
$$
\epsilon'=\tfrac34\left(1+
\frac{\mathrm{Tr}(\Pi P^{\otimes p}\rho^{\otimes p})}
{\mathrm{Tr}(\Pi\rho^{\otimes p})}\right).
$$
In particular this is $3/2$ times the conditional even probability. The global parity of $G$ is even by $x\mapsto-x$. Consequently the same conditional probability is obtained by keeping the even subspace at $\infty$ after contracting the finite inputs against $G$ and multiplying the resulting weights by 3 before conditioning. This identification uses the given enumerator formula and requires no decoder convention.

The cyclic shift partitions nonzero codewords into orbits of length $p$. A fixed word would be constant and its evaluation at 1 would force it to be zero. Hence $W_C(1,-1/2)\equiv1\bmod p$ in $\mathbb Z[1/2]$, so success at zero is nonzero and therefore positive. There are $p$ odd inputs, so the remaining site must be odd. If $z=\langle S^{\otimes n}|G\rangle=6^{-n/2}Z$, this success is $3|z|^2$. Thus $Z\ne0$.

Multiplying finite indices by a nonsquare reverses all finite pair coefficients in the phase. For the full sum also reverse the spin at infinity. This conjugates the phase and changes the product sign for $Z$ only. Hence $T=\overline T$, $Z=-\overline Z$. In $\mathbb Z[\omega]$ this means $T\in\mathbb Z$ and $Z=(1+2\omega)b=i\sqrt3 b$ with $b\in\mathbb Z$.

## 3. The two marked sites

Contract $G$ against $S$ on all sites except $\infty,0$. Let $E$ be the even-even amplitude matrix in the orthonormal basis $|0\rangle,(|1\rangle+|2\rangle)/\sqrt2$. In particular
$$
E_{00}=t_0=3^{-n/2}2^{-(p-1)/2}T.
$$
This matrix is symmetric. Inversion $j\mapsto1/j$ interchanges $\infty,0$ and preserves the quadratic phase upon multiplying each other coordinate by $\chi(j)$. For finite nonzero pairs this follows from $\chi(1/j-1/k)=\chi(j)\chi(k)\chi(j-k)$, and the two marked rows are interchanged by the same signs. On the contracted sites the signs multiply to $(-1)^{(p-1)/2}=1$.

For $F_{jk}=3^{-1/2}\omega^{jk}$ we have $FS=iS$ and $F^{\otimes n}G=-G$. For the latter identity complete the square, using $Q^{-1}=-Q$ over the ternary field. The remaining normalized Gauss sum is $(-i)^n$ times the ternary quadratic character of $\det Q$, by diagonalizing the form and summing each coordinate. The one-dimensional sum for coefficient $1/2$ is $-i$. Over the reals $Q$ has eigenvalues $\pm\sqrt p$ in equal numbers by its trace and square, so $\det Q=(-p)^{n/2}\equiv1\bmod3$. Also $n\equiv2\bmod4$.

Since $i^{p-1}=1$, contraction gives
$$
F_e E F_e=-E,\quad F_e=3^{-1/2}\begin{pmatrix}1&\sqrt2\\\sqrt2&-1\end{pmatrix}.
$$
Solving on symmetric matrices yields
$$
E=t_0\begin{pmatrix}1&-1/\sqrt2\\-1/\sqrt2&-1\end{pmatrix},\qquad
\|E\|_{\rm F}^2=3|t_0|^2 .
$$
Each site has odd weight $1-2\epsilon/3$ and each even basis vector has weight $\epsilon/3$. Even output requires an odd number of even inputs. The one-even contributions are identical by translations on $\mathbb F_p$, so the derivative of the unconditioned accepted even weight is $3(p/3)\|E\|_{\rm F}^2$. Its constant term vanishes. Dividing by $3|z|^2$ and multiplying by $3/2$ gives
$$
\lambda=\frac p2\frac{\|E\|_{\rm F}^2}{|z|^2}=2p(T/b)^2 .
$$
If $E=0$ the first possible even weight uses three even inputs. Since $2p$ is nonsquare, $\lambda$ cannot equal 1. Analyticity at zero and positivity of success there now prove the strict threshold test.

## 4. A family with unavoidable linear response

Suppose $h=(p-1)/4=\ell^a$ with $\ell$ an odd prime and $a\ge1$. Then $\ell\ne3$ since $p\equiv5\bmod12$. The order-$h$ subgroup $H$ of $\mathbb F_p^\times$ consists of squares and acts on the summands of $T$. Modulo $\ell$ in $\mathbb Z[\omega]$, only configurations fixed by $H$ survive since every other orbit has size divisible by $\ell$. There are four independent spins, one on each coset $g^iH$, $0\le i<4$, for a primitive element $g$.

Restrict $A$ to vectors zero at the index 0 and constant on each coset, retaining just the four coset outputs. Write $B_{ij}=\sum_{v\in g^jH}\chi(u-v)$ for $u\in g^iH$. These entries are independent of $u$, symmetric by equal coset sizes, and shift by one in both indices reverses sign. Thus
$$
B=\begin{pmatrix}
a_0&u_0&c&-u_0\\
u_0&-a_0&-u_0&-c\\
c&-u_0&a_0&u_0\\
-u_0&-c&u_0&-a_0
\end{pmatrix}.
$$
**Accounting for the omitted zero coordinate is essential.** For vectors $(v,w,-v,-w)$ the full $A$ has zero output at 0 because $h(v-w-v+w)=0$. The subspace is preserved by $B$, and the all-ones matrix annihilates these vectors. Thus on the two free entries the matrix
$$
\begin{pmatrix}a_0-c&2u_0\\2u_0&c-a_0\end{pmatrix}
$$
squares to $pI_2$. Modulo 3 this gives $(a_0-c)^2+4u_0^2=-1$, forcing both summands nonzero. In particular $hu_0\ne0\bmod3$.

Internal coset pairs give zero total phase exponent by the alternating diagonal and $s_i^2=1$. The product of the signs is $s_0s_1s_2s_3$ since $h$ is odd. The remaining exponent is
$$
hu_0(s_0-s_2)(s_1-s_3)+hc(s_0s_2-s_1s_3).
$$
For equalities $s_0=s_2$ and $s_1=s_3$ both true, the contribution is 4. When both fail it is $2(\omega+\omega^2)=-2$. When exactly one holds the total is $-4(\omega^{2hc}+\omega^{-2hc})$. Hence $T\equiv-6$ if $3\mid c$ and $T\equiv6$ otherwise, modulo $\ell$. Neither residue is zero. This proves the obstruction, including $p=53$ with $h=13$. Nonzero slope alone does not tell on which side of 1 the slope lies.
