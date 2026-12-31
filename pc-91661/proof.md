# Strictly beating the dimension-ratio threshold on every balanced cut

Denis Titov (DTitovAI) · [PC-91661](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91661) · [Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/16467)

## 1. Result

Take $s\in\{0,1\}$, $n=2k+s$, $d=2^k$, $e=2^{k+s}$, $L=de$ and $\theta=d/e$. For a $k$-subset $A$ of the sites write $F_A=d\operatorname{tr}(\rho_A^2)$ for the normalized purity.

**Theorem.** There are absolute constants $c>0$ and $k_0$ such that for each $k\ge k_0$ and each $s\in\{0,1\}$ there is a pure state of $n$ qubits, with computational-basis amplitudes all of modulus $1/\sqrt L$, for which
$$
\max_{|A|=k}(F_A-1)
\ \le\ \theta-\frac{c}{\sqrt{k+1}}\left(\frac{3}{4\sqrt{2}}\right)^k. \tag{1}
$$

In particular **yes**, $D_k<1$ eventually in PC-91661 ($s=0$). The other parity gives strict inequality at the threshold $1/2$. [Zhang, Han and Zhang, Sections 3.2 and 3.4](https://arxiv.org/abs/2612.44297) give the asymptotic threshold and leave the fixed tolerance $\theta$ open. The improvement in (1) goes to zero. It gives no improvement by a fixed constant and does not optimize the decay rate.

**Idea.** At random flat phases the typical fluctuations of $F_A$ are of order $1/d$. We need a simultaneous correction. Average the negative phase gradients over all the cuts. Their mean squared length in our normalization is $\mu$, with $d\mu$ exponentially large in $k$. The key estimate is that each gradient's inner product with the average has standard deviation $O(1/d)$. This allows one normalized step of size $1/\sqrt d$ to decrease all purities by much more than their initial fluctuations, with a Taylor cost of order $1/d$.

## 2. Rectangles and phase derivatives

Let $z_x$ for $x\in\{0,1\}^n$ be independent uniform fourth roots of unity. Use amplitudes $z_x/\sqrt L$, and write $Z_A$ for the $d$ by $e$ array of the **unscaled** phases with row bits in $A$. For $x$ a marked corner, $u\ne0$ supported on $A$ and $v\ne0$ supported on $A^c$, put
$$
R(x,u,v)=z_x z_{x+u+v}\overline{z_{x+u} z_{x+v}},
$$
where addition on bit strings is XOR. Denote this collection at $x$ by $\mathcal R_A(x)$, and also refer to its four-element supports as rectangles. A marked support determines its two neighbors up to order, since among the three displacements $u,v,u+v$ only $u,v$ are disjoint. Thus even across different cuts the same marked support has the same character.

Expanding the row Gram matrix gives
$$
 F_A=\frac{\operatorname{tr}[(Z_AZ_A^*)^2]}{d e^2}
 =1+\frac d e-\frac1e+\frac1{d e^2}
   \sum_x\sum_{R\in\mathcal R_A(x)}\operatorname{Re}R. \tag{2}
$$
The equal-row and equal-column contributions are $de^2$ and $d^2e$, with intersection $de$. The remainder has mean zero. Every nondegenerate support occurs with four marks. The characters on independent fourth roots are orthogonal unless their exponent vectors coincide modulo four. There are $O(d^4)$ marked rectangles, with bounded multiplicity for each character including its possible conjugate, so
$$
\|F_A-\mathbb EF_A\|_{L^2}=O(d^{-1}). \tag{3}
$$
All implicit constants below are uniform in the cuts and $s$.

Write $\langle f,h\rangle=L^{-1}\sum_x f(x)h(x)$ on real arrays. Set
$$
g_A(x)=\frac1e\sum_{R\in\mathcal R_A(x)}\operatorname{Im}R,\qquad
g=\frac1M\sum_A g_A,\qquad M=\binom{2k+s}{k}.
$$
Along $z_x(t)=z_x\exp(it h(x))$ for any fixed real $h$, (2) gives
$$
 F'_A(0)=-4\langle h,g_A\rangle . \tag{4}
$$
Indeed the phase combination in a marked term is $h(x)+h(x+u+v)-h(x+u)-h(x+v)$. Re-marking at either adjacent corner conjugates $R$, cancelling the minus sign on that corner. Each of the four contributions is equal after summation.

## 3. The shared gradient signal

Fix a mark $x$ and write $j=|A\cap B|$. Distinct marked supports contribute zero to the expectation of the product of imaginary parts. An identical marked support contributes $1/2$ since its character is uniform on fourth roots. The displacements either keep their roles in the two cuts or swap them. Hence
$$
\mathbb E[g_A(x)g_B(x)] =
\frac{(2^j-1)(2^{j+s}-1)+(2^{k-j}-1)^2}{2e^2}. \tag{5}
$$
For a fixed $A$ there are $\binom{k}{j}\binom{k+s}{k-j}$ such $B$. Put $H_A=\langle g_A,g\rangle$. By symmetry the expectation of $H_A$ is independent of $A$, and equals $\mathbb E g(x)^2$ for every $x$. Call this common quantity $\mu$. Retaining only the first summand in (5) gives
$$
\mu\ \ge\ \frac{ \sum_{j=0}^k\binom{k}{j}^2(2^j-1)^2}{2e^2 M}
\ \ge\ \frac{(3^k-2^k)^2}{2e^2 M(k+1)}
\ \ge\ c_0\,\frac{(9/16)^k}{k+1}. \tag{6}
$$
We used Cauchy–Schwarz, $e\le2d$ and $M\le2d^2$. In particular $\sqrt{d\mu}$ grows faster than any power of $k$.

## 4. Uniform variance bound for the gradient Gram matrix

**Lemma.** For any two cuts, including equal or complementary ones,
$$
\left\|\langle g_A,g_B\rangle-\mathbb E\langle g_A,g_B\rangle\right\|_{L^2}\le C/d. \tag{7}
$$

**Proof.** Before dividing by $Le^2$ we sum $\operatorname{Im}R\operatorname{Im}S$ over $x,R\in\mathcal R_A(x),S\in\mathcal R_B(x)$, where the sum over $x$ is over all marks. Expand each product into four characters $R^{\pm1} S^{\pm1}$ with coefficients of modulus $1/4$. Centering deletes the constant character. In any group with at most $N$ terms and at most $J$ occurrences of any one remaining character, orthogonality gives squared norm at most $NJ$ before normalization. We bound these quantities for three groups.

* **One common vertex.** There are $O(d^6)$ terms by choosing $x$ and both marked rectangles. The six vertices with odd exponents modulo four are precisely the two unshared triples, even if the common vertex cancels. There are boundedly many partitions of these six vertices into two ordered triples. The XOR of the vertices of either triple recovers $x$, since the XOR on a rectangle is zero. The two supports, the mark and the two fixed cuts leave boundedly many terms. Thus $J=O(1)$.
* **Two common vertices.** In a fixed $d$ by $e$ array any two distinct entries belong together to at most $\max(d,e)$ rectangles. If in different rows and columns they determine the rectangle. If in the same row or column there is just one more row or column to choose. Choose $x$, the first rectangle, the other common vertex among its three remaining corners, then the second rectangle through these two vertices. This gives $O(d^5)$ terms. A nonconstant character here has exactly four odd positions. Partition them into the two unshared pairs in boundedly many ways. Complete the first pair in the $A$ array in $O(d)$ ways. Its two additional corners must be the shared pair, leaving only two choices of mark. Together with the other unshared pair this also specifies the second support. Thus $J=O(d)$, including when both shared positions have exponent zero.
* **Identical support.** Three common vertices force the fourth by XOR. Identical supports give $O(d^4)$ terms. The common mark fixes the same opposite corner in the two cuts. The surviving characters have exponent two modulo four on all four positions and determine the support. Hence $J=O(1)$.

The triangle inequality now bounds the centered norm by $O(d^3)/(Le^2)=O(1/d)$. This proves (7). In particular, averaging in $B$ gives
$$
\|H_A-\mu\|_{L^2}\le C/d . \tag{8}
$$
No decorrelation across cuts is assumed.

## 5. A simultaneous good starting point

For clarity we give the required moment estimate. If $P$ is a real multilinear polynomial of degree at most $r$ in independent fair signs, then for every integer $p\ge1$,
$$
\|P\|_{2p}\le(2p-1)^{r/2}\|P\|_2. \tag{9}
$$
Indeed the binomial expansion gives $\mathbb E_\epsilon(a+\epsilon b)^{2p}\le(a^2+(2p-1)b^2)^p$, since the ratio $\binom{2p}{2j}/\binom pj$ is the product over $\ell=1,\ldots,j$ of $(2p-2\ell+1)/(2\ell-1)$. For $P=U+\epsilon V$ the triangle inequality in $L^p$ gives $\|P\|_{2p}^2\le\|U\|_{2p}^2+(2p-1)\|V\|_{2p}^2$. Induct on the number of signs with degrees at most $r,r-1$ for $U,V$ and use $\|P\|_2^2=\|U\|_2^2+\|V\|_2^2$, with constants handled directly.

Realize each $z_x$ as $e^{-i\pi/4}(\epsilon_x+i\eta_x)/\sqrt2$ with independent signs. Thus $F_A$ and $g(x)$ have degree at most four, $H_A$ at most eight after reducing squared signs. Apply (9) with $p=k+2$ to (3) and (8). By Markov's inequality at three times the moment norm and a union bound over $M\le 2d^2$ cuts, except with probability at most $2M\,3^{-2p}=o(1)$,
$$
\max_A |F_A-\mathbb EF_A|\le C k^2/d,\qquad
\max_A |H_A-\mu|\le C k^4/d .
$$
In particular every $H_A\ge\mu/2$ for large $k$ by (6). Also (9) with $p=2$ gives $\mathbb E[g(x)^4]\le 3^8\mu^2$, so with probability at least $3/4$,
$$
 L^{-1}\sum_x g(x)^4\le 4\cdot 3^8\mu^2. \tag{10}
$$

Finally $\max_A\|Z_A\|_{\rm op}\le C\sqrt d$ with probability $1-o(1)$. For fixed complex unit vectors $a,b$, the independent centered real parts of the terms in $a^*Z_A b$ have absolute bounds $|a_j b_\ell|$ whose squared sum is one. The same holds for imaginary parts. Thus $\Pr(|a^*Z_A b|\ge t)\le 4e^{-t^2/4}$ by the bounded-sum inequality (or bound each real exponential moment by $\cosh(\lambda |a_j b_\ell|)\le e^{\lambda^2|a_j b_\ell|^2/2}$). Take $1/4$-nets of the two complex unit spheres of sizes at most $9^{2d},9^{2e}$ by disjoint balls of radius $1/8$ about maximal separated sets. The net supremum controls the norm up to a factor two by approximation in each argument. Take $t=C_1\sqrt d$ for a sufficiently large absolute $C_1$ and sum over the nets and cuts.

The three good events intersect for all sufficiently large $k$. Fix one such array of phases.

## 6. One common perturbation

Set $h=g/\sqrt\mu$ at that starting point, keep $h$ fixed, and use $z_x(t)=z_x\exp(it h(x))$ for $0\le t\le d^{-1/2}$. These complex phases preserve normalization exactly. Write $Z(t)$ for any flattening, and $\|\cdot\|_F$ for the Frobenius norm. By (10),
$$
\|Z\|_F=\sqrt L,\quad \|Z'\|_F^2=\sum_x h(x)^2=O(L),\quad
\|Z''\|_F^2=\sum_x h(x)^4=O(L).
$$
Consequently $\|Z(t)\|_{\rm op}\le\|Z(0)\|_{\rm op}+t\sup\|Z'\|_F=O(\sqrt d)$ throughout this interval, uniformly in the cut.

The second derivative of the trace in (2) consists of a fixed number of traces with either two first derivatives or one second derivative. Bound two factors in Frobenius norm (the differentiated ones, supplemented by an undifferentiated one if needed) and the other two in operator norm. The bound by this product follows by grouping cyclically into two products each with one Frobenius factor and using Cauchy–Schwarz. Each trace is $O(Ld)$. Dividing by $de^2$ gives $|F_A''(t)|\le C$.

Use (4) and $H_A\ge\mu/2$ in Taylor's formula at $t=d^{-1/2}$. For every cut at once,
$$
 F_A(t)\ \le\ 1+\theta-1/e+C k^2/d-2\sqrt{\mu/d}+C'/d.
$$
By (6) the two positive errors together are at most $\sqrt{\mu/d}$ for all sufficiently large $k$. The remaining gain $\sqrt{\mu/d}$ is at least the correction in (1) by (6). This proves the theorem with the **same** phases for every cut.

## 7. Explicit sufficient size (optional)

For (1) one can take $k_0=512$ and $c=1/12$. These are conservative constants. Here are details so the large-size estimates can also be checked directly.

* In (3) there are at most $2L(d-1)(e-1)\le16d^4$ signed terms with coefficient $1/2$ before normalization, and at most eight choices of mark and sign per support. Hence the norm is at most $6/d$. In (7) valid $(N,J)$ in the three cases are $(32d^6,80)$, $(96d^5,48e)$ and $(16d^4,16)$. The factors in $J$ are respectively $\binom63\cdot4$, $\binom42\cdot e\cdot2\cdot4$ and $4\cdot4$. Keeping the coefficient $1/4$ gives a bound $50/d$. In (6) use $3^k-2^k\ge 3^k/3$ to take $c_0=1/144$.
* Since $2p-1\le4k$ for $k\ge2$, the two simultaneous errors in Section 5 are at most $288 k^2/d$ and $38400 k^4/d$. Use $t=10\sqrt d$ in the net argument for the initial norm bound $20\sqrt d$. The total failure probability is at most $1/4+2M\,3^{-2(k+2)}+4M\exp((6\log 9-25)d)<1$ for $k\ge512$.
* Inequality (10) gives $\|Z'\|_F\le19d$, $\|Z''\|_F\le230d$, and then $\|Z(t)\|_{\rm op}\le40\sqrt d$. The twelve terms with two first derivatives and four terms with one second derivative are each at most $400d^2\cdot 1600d$ before dividing by $de^2$. Thus the Taylor remainder is bounded by $6\cdot10^6/d$.
* For $k\ge512$,
$$
 d\mu\ge\frac{(9/8)^k}{144(k+1)}\ge 10^8 k^4 .
$$
The second inequality follows at $512$ by integer powers, and the ratio between its sides grows by a factor at least $(9/8)(512/513)^5>1$ per step. This implies $38400 k^4/d\le\mu/2$ and $288 k^2+6\cdot10^6\le\sqrt{d\mu}$, as required.

## Verification scope

The [companion checks](check.py) enumerate small rectangular arrays, Fourier collisions and overlaps, and test the normalization and direction of the derivative independently. They do not certify the asymptotic quantifier. The proof of that quantifier is in Sections 2–7. No assertion about every small size or an efficient search for a good starting state is needed.
