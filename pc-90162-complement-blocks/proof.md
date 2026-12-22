# Independent unitary blocks on complementary strings in two-sided classical shadows

**Partial answer to [PC-90162](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90162).** The optimum in the conjecture holds for the entire direct product of $2^{k-1}$ copies of $U(2)$ acting on complementary computational strings. The blocks can have unrelated phases, mixing angles and determinants. There are no auxiliary qubits.

## 1. Result and comparison

Write $G=\mathbb F_2^k$. A string also denotes its support, $+$ denotes XOR, $\bar t=t+\mathbf1$ and $|t|$ is Hamming weight. Use unsigned Hermitian Paulis, with $\mathcal F_k$ the ones of weight $k$. Put
$$
 S(U)=\sum_{P\in\mathcal F_k}\sum_Q 3^{k-\mathrm{wt}(Q)}
 \left|2^{-k}\operatorname{Tr}(Q^\dagger U P U^\dagger)\right|^2.
$$
This absolute-square form permits the phase convention $X^a Z^b$ in computations. Define
$$
 s_k=\begin{cases}
 (3\cdot 5^k+3^k-6)/4 & k\ \text{odd},\\
 (3\cdot 5^k-3^k+2)/4 & k\ \text{even}.
 \end{cases}
$$

**Theorem.** Suppose $k\ge 5$ and the unitary $U$ preserves each space spanned by $|t\rangle,|\bar t\rangle$. Then $S(U)\le s_k$, with equality attainable. The same upper bound holds with arbitrary single-site unitaries before and after this gate, since their orthogonal conjugation matrices preserve each exact support sector and its squared Euclidean norm. The equality cases inside the stated block family are given in Section 5.

[Nie, Zhang, Wu and Chen, v2](https://arxiv.org/abs/2610.04621v2) prove the Clifford theorem and the unrestricted small-size results. Their question for all unitaries at $k\ge8$ is [#1833](https://github.com/OpenRSI-Foundation/physics-commons/issues/1833). We build directly on [Zhang and Cui, #2067](https://github.com/OpenRSI-Foundation/physics-commons/issues/2067), in particular their [phase autocorrelations and two-site estimate, Sections 1–4](https://github.com/DelicateNorman/pc-90162/blob/c7210b59039a241593bf4609a659d869c5adf838/proof.md). They solve one common collective rotation following an arbitrary diagonal and a parity-controlled permutation following an arbitrary diagonal at even size. Both live in our block family. Here the magnitudes can vary even between pairs of the same parity, and interference involves a variable determinant. The orientation of the two defects in Section 3 is important for this extension. For a different family with a middle Hadamard layer see [Belenky, #3173](https://github.com/OpenRSI-Foundation/physics-commons/issues/3173). We do not resolve the general two-phase Hadamard family or the full conjecture.

## 2. The interference identity

Write
$$
 U|t\rangle=f(t)|t\rangle+g(t)|\bar t\rangle,\quad
 p=|f|^2,\quad q=|g|^2=1-p,\quad w=p-1/2,\quad
 u(t)=f(t)f(\bar t)-g(t)g(\bar t).
$$
Here $u$ is the determinant of the block. Both $u$ and $w$ are complement-invariant, $|u|=1$, and
$f(\bar t)=u(t)\overline{f(t)}$, $g(\bar t)=-u(t)\overline{g(t)}$ by the two-by-two inverse formula.

Use the normalized Walsh transform $\widehat h(r)=\mathbb E_t h(t)(-1)^{r\cdot t}$, with uniform averages. Define
$$
 C(h,l;a)=\Re\mathbb E_t h(t)\overline{l(t+a)},\qquad C_h(a)=C(h,h;a),
$$
$$
 H_h(a,s)=\mathbb E_t h(t)\overline{h(t+a)h(t+s)}h(t+a+s).
$$
The latter is real by translation, symmetric in its arguments, and equals the autocorrelation at $s$ of $h(t)\overline{h(t+a)}$. It has nonnegative Walsh coefficients in $s$ even for non-unit-modulus $h$. Define
$$
 D(h)=\sum_a\sum_{s\subseteq\bar a}2^{k-|s|}(-1)^{|s|}H_h(a,s),
 \qquad I(h)=\sum_a\sum_{s\subsetneq\bar a}2^{k-|s|}(-1)^{|s|}H_h(a,s).
$$
Set $W_r=|\widehat w(r)|^2$ and $B_r=|\widehat{uw}(r)|^2$. Both vanish for odd $|r|$.

We claim the exact identity
$$
 S(U)=I(f)+I(g)+\frac{5^k+(-1)^k}{2}
 -2\sum_r 3^{|r|}\big(5^{k-|r|}+(-1)^k\big)W_r
 +4\sum_r 3^{|r|}B_r. \tag{1}
$$

To verify it fix the input $X^a Z^b$. Full support forces $b=1$ off $a$ and leaves $j=|a|$ bits free. On the column $t$ of the conjugated operator the two possible flip masks and their amplitudes after removing $(-1)^{b\cdot t}$ are
$$
\begin{array}{c|l}
 a & f(t+a)\overline{f(t)}+(-1)^{|b|}g(\bar t+a)\overline{g(\bar t)}\\
 \bar a & g(t+a)\overline{f(t)}+(-1)^{|b|}f(\bar t+a)\overline{g(\bar t)}.
\end{array}
$$
For either row the coefficient at output phase mask $b+r$ is its Walsh coefficient at $r$.

* In row one the weight is $\prod_{i\notin a}(2-(-1)^{r_i})$. The two squares give $D(f)+D(g)$ by expanding this product, summing the $2^j$ choices and using autocorrelation. The sign in the cross term sums to zero unless $a=0$. At zero flip the two functions are $p,q$, so this cross term contributes $2(-1)^k\sum_r 3^{|r|}\Re(\widehat p(r)\overline{\widehat q(r)})=2(-1)^k(1/4-\sum_r3^{|r|}W_r)$.
* In row two the weight is $\prod_{i\in a}(2+(-1)^{b_i+r_i})$. Its sum is $4^j$, and its sum with the parity sign is $(-1)^{k-j}2^j(-1)^{a\cdot r}$. Thus the squares give $2\cdot4^j C(p,q;a)$. In the cross term the last character translates the second function by $a$. Its product with the first, conjugating the translated function, is $-q(t+a)p(t)u(t+a)\overline{u(t)}$. This gives $-2(-1)^{k-j}2^j C(up,uq;a)$.
* In $D(f)-I(f)$ we have $s=\bar a$ and $H_f(a,\bar a)=C_{up}(a)$. For $g$ it is $C_{uq}(a)$. Combining these boundaries with the second cross term gives $4\sum_a(-1)^{k-j}2^j C_{uw}(a)$.

Finally $C(p,q;a)=1/4-C_w(a)$. Summing the character at $r$ against $4^{|a|}$ gives $5^{k-|r|}(-3)^{|r|}$, and against $(-1)^{k-|a|}2^{|a|}$ gives $(-3)^{|r|}$. Only even weights enter. This proves (1).

## 3. An interior bound with variable amplitudes

Let $c(t)=(-1)^{\binom{|t|}{2}}$, $h=c v$ and $P=|v|^2$. For disjoint $a,s$ one has $H_h(a,s)=(-1)^{|a||s|}H_v(a,s)$ by expanding the quadratic phase. We prove
$$
 I(h)\le
 \sum_{s\ {\rm even}}2^{k-|s|}\sum_{a\subsetneq\bar s} C_P(a)
 +\sum_{s\ {\rm odd}}2^{k-|s|} C_P(s)
  \sum_{a\subsetneq\bar s}(-1)^{1+|a|}.                         \tag{2}
$$
Here and below even or odd refers to weight. The defect
$$
 L(a,s)=C_P(a)-H_v(a,s)
 =\tfrac12\mathbb E_t|v(t)\overline{v(t+a)}-v(t+s)\overline{v(t+s+a)}|^2
$$
is nonnegative but generally asymmetric. In (2) use $L(a,s)$ for even $s$ and $L(s,a)$ for odd $s$. We give the counting argument to check that no symmetry of $L$ is being assumed.

For odd $s$ put $d=k-|s|$. There is no loss if $d=0,1$. Otherwise take the nonnegative measure of mass $C_P(s)$ given by the squared Walsh coefficients of $v(t)\overline{v(t+s)}$, and let $z=|r\cap\bar s|$. Write $\mu(z)$ for the mass at this count. Adding all $a\subseteq\bar s$ and removing the endpoint gives
$$
 \sum_{a\subsetneq\bar s}(-1)^{1+|a|}L(s,a)=2^d\mu(d)+(-1)^d L(s,\bar s).
$$
This is nonnegative for even $d$. For odd $d\ge3$ it is at least $-2\sum_{0<z<d}\mu(z)$, since $L(s,\bar s)$ is twice the odd mass. For the two-site probes $b\subseteq\bar s$,
$$
 \sum_{|b|=2,\ b\subseteq\bar s} L(s,b)=2\sum_z z(d-z)\mu(z).
$$
Thus each such $L(s,b)$ need pay at most $2^{k-|s|}/(d-1)$ toward the weighted shortfall. This very term occurs in the even-$b$ sum, with $s\subsetneq\bar b$, and is used by only this $s$. Its coefficient $2^{k-2}$ is strictly larger for $k\ge5$ since equality would require $|s|=1,d=3$. This proves (2). Equality requires every even-$s$ interior defect to vanish.

## 4. Intensity coefficients

For $P=p,q$, the Fourier-mode coefficient on the right in (2) for even $t=|r|$ and $n=k-t$ is $A_t+B_t'$ where
$$
 A_t=(5^n-3^t)/2,\qquad
 B'_t=(-1)^{k-1}(3^n-3^t)/2-\mathbf1_{k\ {\rm odd}}.
$$
Indeed the even-$s$ sum with the full complement included gives $\sum_{s\ {\rm even},\,s\supseteq r}4^{k-|s|}=(5^n+3^n)/2$. The removed terms contribute $(3^n+3^t)/2$. For the odd-$s$ sum the inner signed count is $(-1)^d$ when $d>0$ and zero at $d=0$, giving the second formula by the binomial theorem.

Put $c_t=2(A_t+B'_t)$. The two intensity spectra sum to $\mathbf1_{r=0}/2+2W_r$. Hence $I(f)+I(g)\le c_0/4+\sum_r c_{|r|}W_r$. In (1) the resulting constant is exactly $s_k$. Parseval gives $\sum_r B_r=\sum_r W_r$, so
$$
 S(U)-s_k\le \sum_{|r|\ {\rm even}} P_{|r|} W_r,\qquad
 P_t=c_t-2\cdot3^t(5^n+(-1)^k)+4\cdot3^{k-(k\bmod2)}.          \tag{3}
$$
* For even $k$, $P_t=5^n-3^n+3^t(4\cdot3^n-2\cdot5^n-2)$. This is zero at $n=0$ and equals $16(1-3^t)<0$ at $n=2$. For even $n\ge4$, $5^n>4\cdot3^n$, giving strict negativity.
* For odd $k$, $P_t=5^n+3^n-2+3^t(4\cdot3^{n-1}-2\cdot5^n)$. At $n=1$ it equals $6(1-3^t)<0$. For $n\ge3$ use $5^n>3^n+4\cdot3^{n-1}$.

The bound follows. Choosing $f=c/\sqrt2$, $g=ic/\sqrt2$ gives equality by (1)–(2).

## 5. Equality

Here is a characterization within the block family, always subject to its unitarity relations.

1. **Balanced blocks.** Both $f$ and $g$ equal $c/\sqrt2$ times respective product phases $\gamma\prod_j a_j^{t_j}$, with every constant of modulus one.
2. **Permutation blocks, only for even $k$.** $p$ is the indicator of one parity class, $u$ is constant, and for each $h=f,g$ one has $L(a,s)=0$ with $v=h/c$ for all even $s$ and $a\subsetneq\bar s$. These finite phase identities are one way to state the criterion without choosing phases at zeros. Both choices of parity occur, for instance by restricting $c$ to the two respective classes for $f,g$.

Indeed (3) forces $w=0$ for odd $k$ and $w(t)=\lambda(-1)^{|t|}$ at even $k$. If $\lambda\ne0$ then equality in the determinant estimate requires $uw$ to have only the weight-$k$ coefficient, so $u$ is constant. For $|\lambda|=1/2$ the odd-$s$ terms in (2) have zero derivative mass and this gives exactly case 2.

For the remaining cases both functions have full support and their magnitudes depend only on parity. For either $h$, let $z$ be the phase of $v=h/c$. Vanishing of $L(e_i,s)$ for every two-site $s$ off $i$ makes $z(t+e_i)/z(t)$ at $t_i=0$ depend only on the parity of $t$, since such $s$ generate the even shifts off $i$. Write the two possible ratios as $a_i,a_i b_i$. Two orders of adding $e_i,e_j$ to zero give $b_i=b_j=b$. Integrating from zero yields the phase $\gamma b^{\lfloor |t|/2\rfloor}\prod_i a_i^{t_i}$. Absorbing a square root of $b$ into each factor leaves a product phase times $\eta^{|t|\bmod2}$. For odd $s$ and even $a$ the defect $L(s,a)$ now vanishes. For odd $s,a$ its sign in (2) is positive and it vanishes for disjoint singletons only if $\eta^2=1$, since both magnitudes are nonzero. Thus equality forces a product phase, with the possible parity sign absorbed. When $k$ is even this makes $u(t)=f(t)f(\bar t)/p(t)$ a constant times $(-1)^{|t|}$, precluding nonzero $\lambda$. Case 1 is sufficient by (1) and (2).

The argument uses the two output masks $a,\bar a$ for each input. Coupling different complement pairs removes this restriction. No conclusion about optimality over all $U(2^k)$ follows from (3).
