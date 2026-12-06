# Ordered bulk correlators by affine fixed points and quadratic sums

## Statement

Fix a prime $p\ge5$. Each site has dimension $d=p^2$ and basis labels $(a_i,b_i)$ over $\mathbb F_p$. For a pair of sites collect the two $a$ coordinates in a column $a$ and similarly for $b$. Put

$$
 M=\begin{pmatrix}1&1\\1&2\end{pmatrix},\qquad \omega=e^{2\pi i/p}.
$$

Choose any two-component polynomial $P(a)$ of degree at most two, and any polynomial $\phi(a,b)$ of weighted degree at most three, with weights $1$ for $a$ and $2$ for $b$. On every bond use the same gate

$$
 U|a,b\rangle=\omega^{\phi(a,b)}|Ma,Mb+P(a)\rangle.
$$

One period $W$ acts first on bonds $(2j,2j+1)$, then on $(2j+1,2j+2)$. Translation invariance is with the usual two-site brickwork cell. Work in the infinite-temperature tracial state. Time is in integer periods.

**Theorem.** This family is interacting, dual-unitary and mixing. Connected two-point functions of any two fixed finite observables vanish exactly for all sufficiently large time differences, uniformly over relative cell translations. For any fixed $n$, one can evaluate the ordered infinite-chain trace of $\prod_{j=1}^n W^{-t_j} A_j(x_j) W^{t_j}$ for arbitrary single-site operators, sites, times and operator order in polynomial cost in the space and time spans. For each Weyl word the answer is a cyclotomic sum with explicit integer multiplicities. No average over gates, spacetime, initial phases or orderings is involved.

The result includes nonlinear, non-Clifford gates, for example $P(x,y)=(x^2,0)$ with any allowed phase. The question asks for a mixing family. We do not assert an algorithm for an arbitrary dual-unitary gate.

## 1. Gates and time evolution

Any two of the four site labels on a gate determine the other two. This follows first for $a$ by invertibility of $M$ and nonvanishing of all its entries, then for $b$ by subtracting the now known $P(a)$. In each two-versus-two flattening the gate is a permutation with phases, hence unitary. With one input fixed, superposing distinct values on the other creates orthogonal labels on both outputs and thus entanglement. For the example, pulling output $Z_{b,1}$ back through one gate gives the phase $\omega^{b_1+b_2+a_1^2}$, which is not a Pauli character of the four prime-dimensional registers.

On any finite even ring the full Schrödinger evolution through $t$ periods has the form

$$
 W^t |z\rangle=\omega^{\Phi(z)}|F(z)\rangle,\quad
 z=(a,b),\qquad F(z)=(La,Lb+Q(a)).
$$

Here $L$ is the same invertible linear evolution for both species, $\deg Q\le2$, $\deg_w\Phi\le3$. All data can depend on $t$. This follows by substitution, since coordinates of each weight map to polynomials of at most that weight. Inverting the linear part and subtracting $Q$ preserves the same form, with phase $-\Phi\circ F^{-1}$. Hence the assertion holds for signed times too.

## 2. Pulling back an insertion

Write $X^s Z^r|z\rangle=\omega^{r\cdot z}|z+s\rangle$. Its pullback through $W^t$ sends

$$
 (a,b)\mapsto (a+h,b+k(a)),\quad
 h=L^{-1}s_a,\qquad k(a)=L^{-1}\{s_b+Q(a)-Q(a+h)\}.
$$

Here $k$ is affine. The phase exponent is

$$
 r\cdot F(z)+\Phi(a,b)-\Phi(a+h,b+k(a)).
$$

It has ordinary degree at most **two**. Indeed, $\Phi=f_3(a)+b^T f_1(a)$ with the subscripts denoting upper degree bounds. The cubic difference drops one degree, the coefficient of $b$ in the difference is constant and the remaining product has degree at most two. Multiplication in any order therefore preserves an affine basis permutation with a quadratic phase. No commutation of different insertions is needed.

## 3. Mixing, including extended probes

Represent a finitely supported two-sublattice pattern by a column of Laurent polynomials in $z$, assigning power $z^j$ to cell $j$. One period on the linear species is

$$
 B(z)=\begin{pmatrix}2&z\\z^{-1}&1\end{pmatrix} M,
 \qquad \det B=1,\qquad \mathrm{tr}\,B=4+z+z^{-1}.
$$

Indeed, in the second half-step an even output receives its left neighbor and twice itself, while an odd output receives itself and its right neighbor. Both $C=B^{-1}$ and the transpose evolution $C=B(z^{-1})^T$ have the same determinant and trace.

For either $C$ and any finite nonzero pattern $v$, the support diameter of $C^t v$ tends to infinity. Otherwise a subsequence of bounded diameters repeats a pattern modulo translations, because the alphabet is finite. Invertibility then gives $C^m v=z^k v$ for some $m>0$ and integer $k$. Over the algebraic closure of $\mathbb F_p(z)$ an eigenvalue $\alpha$ of $C$ satisfies $\alpha^m=z^k$. Write $z=w^m$ there. Then $\alpha=\zeta w^k$ for a constant root of unity $\zeta$, even if $p$ divides $m$. The identity

$$
 \zeta w^k+\zeta^{-1}w^{-k}=4+w^m+w^{-m}
$$

is impossible by independence of Laurent monomials. In particular the constant term on the right is nonzero.

Expand both finite probes in Weyl words. For a nonidentity word at the late time consider, in order, its first nonzero item among $s_a,s_b,r_b,r_a$.

* For $s_a\ne0$ the pulled-back $a$ shift is $B^{-t}s_a$. A translated fixed probe cannot cancel a shift of unbounded diameter.
* If $s_a=0$ and $s_b\ne0$, the $b$ shift is $B^{-t}s_b$, and the same argument applies.
* If both shifts vanish, the pulled-back word is diagonal. A second word with a nonzero shift has zero trace against it. Otherwise sum over $b$ first. For $r_b\ne0$ its frequency is $(B(z^{-1})^T)^t r_b$, which cannot be canceled by the second word.
* With $r_b=0$ only the analogous $a$ frequency remains.

These arguments take place on the infinite chain, or on a ring large enough for each fixed spacetime configuration. Either parity of a translated probe gives just one of two finite templates. The identity contributions factor. This proves the asserted two-point mixing for all finite supports. It makes no assumption about higher-order mixing.

## 4. Exact trace and cost

Translate the time origin to the earliest insertion by invariance of the trace. Let $T$ and $X$ denote the time and site spans. A ring of even length $N>X+4T+4$, with both ends padded and sublattice parity preserved, contains all backward cones. Local conjugation propagates by at most one bond per half-step. The normalized trace on this ring therefore gives the infinite-chain answer exactly.

Expand each insertion in the $p^4$ single-site Weyl matrices using normalized Hilbert-Schmidt coefficients. For each ordered word use Section 2 to write its action as $|z\rangle\mapsto\omega^{q(z)}|Az+c\rangle$, with $q(z)=z^T H z+l^T z+q_0$, $H$ symmetric. One can recover all coefficients just by running the word on basis inputs

$$
 0,\quad e_i,\quad -e_i,\quad e_i+e_j \quad(i<j).
$$

First differences recover the affine image. Half-differences at opposite vectors give $l_i$, half-sums minus $q_0$ give $H_{ii}$, and mixed differences divided by two give $H_{ij}$. Retain the accumulated phase even when the image differs from the input.

Solve $(A-I)z=-c$. An inconsistent system contributes zero. Otherwise substitute $z=u+By$ using any particular solution and kernel basis. By symmetric elimination diagonalize the restricted quadratic form, transforming its linear part at the same time. With no nonzero diagonal, any nonzero off-diagonal gives a pivot after adding two basis vectors since $p$ is odd. For resulting exponent $q_*+\sum_i (a_i y_i^2+b_i y_i)$, initialize a length-$p$ histogram at $q_*$ with unit mass. For each coordinate convolve it cyclically with the counts of $a_i y^2+b_i y$ for $y\in\mathbb F_p$. This includes null directions. If the final counts are $m_j$, the exact normalized contribution is

$$
 p^{-2N}\sum_{j=0}^{p-1}m_j\omega^j.
$$

Multiply by the original Weyl coefficients and sum. Arbitrary input coefficients may simply be kept symbolic. The interpolation implementation needs $O(N^2)$ basis trajectories of cost $O(nN(1+T))$ each, plus cubic field elimination and $O(Np^2)$ integer operations per word. Counts have $O(N\log p)$ bits. Taking $N=O(1+X+T)$ gives a polynomial for fixed $p,n$, with at most $p^{4n}$ words. The time ordering does not affect this bound.

## 5. A nonzero check

Use the example above at $p=5$. After one full period the $b$ coordinate at site 1 is

$$
 b_0+2b_1+b_2+b_3+a_2^2+(a_0+2a_1)^2.
$$

Insert $Z_b$ there at time one and $Z_b^{-1},Z_b^{-2},Z_b^{-1},Z_b^{-1}$ at sites $0,1,2,3$ at time zero. The resulting five-point trace is the square of $5^{-1}\sum_{x=0}^4\omega^{x^2}$, hence $1/5$. All insertions are traceless. Weyl insertions may also be resolved into Hermitian parts by multilinearity. The accompanying program checks this example, noncommuting orderings and additional finite ring cases. The large-distance statements follow from the proof.
