# Strong unextendibility of the prescribed quadratic-residue triple in dimension 17

**Theorem.** In dimension $17$ no unit vector is unbiased to the three bases in [PC-11816](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11816). In particular no fourth basis exists in this dimension. This is a partial answer to the all-primes question. [Grassl, McNulty, Mišta and Paterek, §IV, Lemma 3 and the paragraph after (21)](https://arxiv.org/abs/1611.08962) give the triple and report the case $13$.

The proof uses a prime divisor of $p-4$ to turn the third measurement into a reflection on reduction. Some Fourier submatrices have deficient rank in that characteristic. A first-order condition in *both* directions is needed. Sections 1–3 give a necessary test also for other primes $p\equiv1\pmod4$, with an odd prime $\ell\mid p-4$, $p>5$. Section 4 checks it for $(p,\ell)=(17,13)$.

## 1. Equations and reduction

Write $\zeta=\exp(2\pi i/p)$, $\chi(0)=0$ and $\chi(j)$ equal to the Legendre symbol otherwise. Write $\delta$ for the indicator of zero and $U_\pm x(k)=\sum_j\zeta^{\pm jk}x_j$, with indices in $\mathbb Z/p\mathbb Z$. Set $a=1/(1+\sqrt p)$ and $b=i\sin\theta$, so $b^2=a^2-1$. The unnormalized seed is $a+(1-a)\delta+b\chi$.

Applying $U_+/\sqrt p$ to this seed gives $a+(1-a)\delta+\epsilon b\chi$ for a sign $\epsilon$. At zero this follows from $1+(p-1)a=\sqrt p$. At the other frequencies use $(1-a)/\sqrt p=a$ and $\sum_j\chi(j)\zeta^j=\epsilon\sqrt p$ by character symmetry and Parseval. Translates of the seed pick up Fourier characters.

In Fourier coordinates a common unbiased vector has phases divided by $\sqrt p$. Their Fourier sums must have modulus $\sqrt p$, both directly and after division by the Fourier seed. Conjugate the phases (this reverses frequencies) and normalize at zero. With $x$ the resulting phases, $y_j=1/x_j$, and $D$ minus the Fourier seed, necessarily
$$
 x_0=y_0=1,\quad x_jy_j=1,\quad
 (U_+x)(U_-y)=p,\quad
 (U_+(Dx))(U_-(D^{-1}y))=p. \tag{1}
$$
These are pointwise equalities. Specifically
$$
 D=-a+(a-1)\delta+u\chi,\qquad D^{-1}=-a+(a-1)\delta-u\chi,\qquad u=-\epsilon b .
$$

By the weak Nullstellensatz, a complex solution to these polynomial equations yields a solution over the algebraic numbers. Reciprocal variables are retained separately. Embed the coefficient field and solution in a finite extension of $\mathbb Q_\ell$ with $\sqrt p\equiv-2$. This choice exists by Hensel's lemma since $\ell$ is odd and divides $p-4$, and the embedding extends to the finite algebraic extension. Then $a\equiv-1$, $u$ has strictly positive valuation and $a-1$ is a unit. Both multipliers reduce to $1-2\delta$. The reduction $w$ of $\zeta$ is a primitive $p$-th root since $\ell\ne p$ and $\Phi_p(1)=p$. Use hats for the plus Fourier transform over the residue field and checks for the minus transform. All rank tests may be performed over $\mathbb F_\ell(w)$ even for solutions over its algebraic closure.

## 2. If all $x_j$ are units

Write $f,g$ for the reductions of $x,y$ and $A=\widehat f$, $B=\check g$. From (1)
$$
 AB=p=4,\qquad (A-2)(B-2)=4,\qquad A+B=2.
$$
If $\ell=3$ this gives constant $A=1$, inconsistent with all $f_j$ being nonzero. Otherwise $A$ takes values in $\{1+d,1-d\}$ with $d^2=-3$. Let $n$ be the number of occurrences of $1+d$. Since $\sum_k A_k=p f_0=p$, we have $2n-p=0\bmod\ell$.

For each nonzero shift $t$, $\sum_k A_k B_{k+t}=0$ by Fourier orthogonality and $f_jg_j=1$. Let $r$ be the number of switches from the first level to the second under this shift. The reverse switch count is also $r$. Entries staying at their level contribute $p$ each. A pair of opposite switches contributes $(1+d)^2+(1-d)^2=-4$. Hence
$$
 0\le r\le\min(n,p-n),\qquad p^2-3pr=0\bmod\ell.
$$
For $17,13$ we obtain $n=2$ or $15$, while $r\equiv10\pmod{13}$. This is impossible.

## 3. If some $x_j$ is a nonunit or nonintegral

Scale $x,y$ separately to integral vectors $X=\alpha x$, $Y=\beta y$ each with some unit entry. The nonzero reductions $f,g$ have disjoint supports, since $\alpha\beta$ has strictly positive valuation by $x_jy_j=1$ and the distinct valuations among the $x_j$. Both scalars are integral by the normalization at zero. The Fourier products of the scaled pairs in (1) equal $p\alpha\beta$. Consequently
$$
 \widehat f\,\check g=0,\qquad
 (\widehat f-2f_0)(\check g-2g_0)=0.
$$
If $f_0$ is nonzero then $g_0=0$ and subtraction gives $\check g=0$, a contradiction. The reverse argument also applies, so $f_0=g_0=0$. Thus $\alpha,\beta$ both have positive valuation.

**First-order test.** The function $\widehat{\chi f}$ must be constant on $\operatorname{supp}\check g$, and $\check{\chi g}$ must be constant on $\operatorname{supp}\widehat f$. Indeed, on the first support $U_-Y$ and $U_-(D^{-1}Y)$ are units, since their reductions coincide there. The corresponding two plus factors both have valuation $v(\alpha)+v(\beta)$. Subtracting $-a$ times the first plus factor from the second gives
$$
 v\big((a-1)\alpha+u U_+(\chi X)(k)\big)\ \ge\ v(\alpha)+v(\beta)>v(\alpha).
$$
Thus $v(\alpha)\ge v(u)$, since otherwise cancellation is impossible. Divide by $u$ and reduce. The resulting value of $\widehat{\chi f}(k)$ is independent of $k$. Interchanging the roles, signs and multipliers proves the other assertion. This handles arbitrary ramification, including valuations smaller than one in the usual normalization.

**Finite search.** Let $s,t$ be the sizes of the two time supports. We have $s+t\le p-1$. Since the frequency supports are disjoint, the numbers of zeros of the two frequency vectors sum to at least $p$. One therefore has strictly more zeros than its time support size. Name it $\widehat f$, interchanging the pair and reversing frequencies if needed. Take its time support $S$, $|S|=s$, and any $s+1$ of its Fourier zeros $R$. Necessarily
$$
 (w^{ij})_{i\in R,\,j\in S}\ f|_S=0,\qquad 1\le s\le p-2 .
$$

We may take $S$ up to affine maps $j\mapsto A j+B$ with $A\ne0$, and then $R$ up to translations. The omitted time origin must now be tracked as $o\notin S$. In fact the affine map sends frequencies to $i/A$ with factors from translation. A frequency translation by $c$ is achieved by multiplying the two time vectors by $w^{cj}$ and $w^{-cj}$ respectively in their new coordinates. Both frequency supports then shift by $c$. The character at a difference is multiplied by the fixed sign $\chi(A)$. The correctly rephased tests at origin $o$ are constancy of
$$
 L_f(i)=\sum_j w^{i(j-o)}\chi(j-o)f_j,\qquad
 M_g(i)=\sum_j w^{-i(j-o)}\chi(j-o)g_j
$$
on the opposite supports. The factors from modulation after this rephasing are independent of $i$. These transformations preserve the tests and disjointness. Trying every $o\notin S$ covers the original distinguished zero, even if the chosen support representative contains index 0.

## 4. Exhaustion in characteristic 13

The supplied [check.py](check.py) uses the following exact procedure. Its only inputs are $p=17,\ell=13$ and the arithmetic construction below.

1. Enumerate all support and row representatives as in §3. Check that their orbits cover the respective binomial counts. Use the field $\mathbb F_{13}[t]/(t^4-2)$. Powers of $4+t$ run through all 28,560 nonzero elements as checked directly, proving this quotient is a field. Set $w=(4+t)^{1680}$. Any other primitive root merely permutes the frequencies in both tests.
2. The rank scan represents row $i$ by the coefficients of $X^i$ modulo $\prod_{j\in S}(X-w^j)$. Evaluation at the distinct nodes is invertible. Check the evaluations directly and remove the coordinate rows among the first $s$ powers, with their pivot columns. Perform elimination on the rest. For every deficient matrix solve the original equations by full row reduction. All deficient matrices here have nullity one, which the code requires. Discard a generator with any missing support entry. Arbitrary nonzero scalar multiples satisfy identical support and constancy tests.
3. For each surviving line and origin, take the **entire** zero set of $\widehat f$ and partition it by the values of $L_f$. Each candidate $\check g$ must be supported in a single part $J$. Allow every subset by solving for all coefficients on $J$, with zero coefficients permitted. Inverse transformation forces the matrix $(w^{ji})_{j\in S\cup\{o\},i\in J}$ to have a kernel. The code verifies nullity at most one. For a line recover $g$ by a plus transform up to the harmless factor $p$, and check the second constancy requirement.

The [output](checks.txt) gives 506,909 representative matrix tests, 13 deficient, 119 origin trials with multiplicities, 963 parts and one remaining line. In the field convention of the program the last line occurs at
$$
 S=\{0,1,4,5\},\quad o=11,\quad R=J=\{0,1,4,5,11\}.
$$
Here is a small direct check of that last step. Encode a field element by its four coefficients in ascending degree. With $w=(1,1,11,2)$, take
$
 (f_j)_{j\in S}=\big((4,11,1,1),(9,8,6,6),(10,9,6,12),(3,11,0,7)\big)
$
in the displayed order. These are signed three-row minors using rows $0,1,4$. Direct substitution gives $\widehat f=0$ exactly on $J$. Every $j-o$ for $j\in S$ is a nonsquare, explaining the constant first test on $J$. The frequency vector for the opposite side can be taken to be $f$ supported in $J$ since the Fourier matrix is symmetric and $S\cup\{o\}=J$. Its kernel there is one-dimensional. Take $g=\widehat f$, ignoring a nonzero scalar. Then $M_g(2)=(3,5,4,4)$ and $M_g(3)=(10,8,9,9)$ already differ. The opposite test takes **eight distinct values** there. This eliminates the last possibility. Both cases of (1) are excluded, proving the theorem.

## Relation to other methods

For comparison, [Yu and Qian, PC-11817, §§2–3](https://github.com/hmyuuu/OP/blob/ece0b923af60d4e549d4e59c96146a5e656d3033/problems/PC-011817-weyl-heisenberg-unextendibility/proof.md) use a finite-field support calculation in characteristic two in composite dimensions. Here the two reduced multipliers coincide and their zeroth-order information leaves singular blocks. The arithmetic at a divisor of $p-4$ and the two first-order tests concern the particular prime-dimensional triple. No general Fourier minor nonsingularity in finite characteristic is assumed. The test above gives no all-primes verdict without further work.
