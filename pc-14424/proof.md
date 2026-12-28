# Sharp minimum 2-adic order of Hadamard permanents at powers of two

Partial result for [PC-14424](https://openrsi.foundation/openrsi-physics/commons/p/PC-014424/). The proof is computer-assisted. The two short finite verifications are in [check.py](check.py) and [crosscheck.py](crosscheck.py).

## 1. Results

Let $\mathcal H_n$ consist of all real sign matrices $H$ with $HH^t=nI$. Write $v=\nu_2$, with $v(0)=+\infty$, write $s_2$ for binary digit sum, and let $z(n)$ count zeros in the binary expansion without leading zeros. We use $v(j!)=j-s_2(j)$.

**Theorem 1.** For $n=2^k$ and every $k\ge2$,
\[
 \min_{H\in\mathcal H_n}v(\operatorname{per} H)
       = n-k+\min(k-1,8).
\]
For $k\ge10$ an explicit family attains $n-k+8$, which is $k-9$ below $v(n!)$. In particular all its permanents are nonzero. At $n=1024$ the exact valuation in this family is 1022. The theorem gives the minimum over the class. A zero permanent in the class would have infinite valuation and is not ruled out by a minimum.

Here is a general criterion, also giving orders at which **every** matrix has nonzero permanent. Throughout the proof we normalize row and column zero to all $+1$ by sign changes. This preserves the valuation. On the remaining rows and columns put $C=(1-H)/2$ entrywise. Let $E$ be the number of unordered triples of distinct rows of $C$ with an odd number of common ones. Let $F$ be the number of four-element sets of rows with all four triples counted by $E$. Set
\[
 J(H)= E/2+F\pmod 2.
\]
Integrality of $E/2$ in the range where this is used is proved in §4.

**Theorem 2.** Let $r=v(n)\ge3$, $Q=\min(r,9)$ and suppose
\[
 z(n)\ \le\ r+2^{r-2}+1-Q.                                      \tag{1}
\]
For every normalized $H\in\mathcal H_n$ the rational number $P=\operatorname{per} H/[2(n-1)!]$ has odd denominator in lowest terms. The following congruences hold, with odd denominators inverted:
\[
 \begin{array}{ll}
 P\equiv n/2\pmod {2^r}, &3\le r\le8,\\[2mm]
 P\equiv n/2+2^8 J(H)\pmod {2^9}, &r\ge9.
 \end{array}                                                     \tag{2}
\]
Thus for $3\le r\le8$ and (1), $v(\operatorname{per} H)=v(n!)$. For $r=5,6,7,8$ the respective limits in (1) are $9,17,33,65$ zeros. For example the result covers every matrix of order 768. For $r=9$ the leading bit is $1+J(H)$, and for $r\ge10$ it is $J(H)$. When this bit is one the exact valuation is $n-s_2(n-1)+8$. When it is zero (2) gives only a divisibility statement.

**The divisibility question.** [Wanless (2005), pp. 429–430, end of §2](https://users.monash.edu.au/~iwanless/papers/wangconjLAMA.pdf#page=3) separately describes divisibility by $2^{v(n!)}$ and failure of divisibility by the next power, asking if the observations generalize. Theorem 1 answers the first question negatively. For $n=1024$ the constructed permanent is $2^{1022}$ times an odd integer, so $2^{1023}$ does not divide it. Excess divisibility at 512 would leave this first question undecided.

Theorem 2 extends the range of orders reported in [Lavi's catalogue, Problem 5](https://yair-lavi.com/mincs-list/problem-5/), which lists orders below 512, orders with at most six zero digits and Paley I. It does not subsume all those results. [Chabaud, Theorem 1](https://arxiv.org/pdf/1802.08001) gives $n-1$ for the Sylvester matrix at every power of two from four onwards. [Fimeyer, §2 and §3](https://github.com/AlexisFimeyer/wanless-counterexample/blob/64c4b7b6f40a51be21ed44c43f501658f891de36/paper/wanless-counterexample.tex) gives a congruence at 512 and an example divisible by $2^{512}$. We use his selected-cycle and graph method and explicitly credit the order-512 leading bit to him. Our contribution is the uniform precision argument across orders, the triple formula, the construction propagating a nonzero bit and the sharp minimum. The defect below $v(n!)$ in our examples is unbounded. No claim is made about the exact value of Fimeyer’s example. The question of whether a real Hadamard permanent can vanish for any order greater than two is attributed to Wang (1974) in both Wanless and Lavi.

**Related Physics Commons submission.** [#11197](https://github.com/OpenRSI-Foundation/physics-commons/issues/11197) uses odd-prime congruences for Paley II matrices and doubles. Its orders $2(q+1)$ and $4(q+1)$ with $q>1$ and $q\equiv1\pmod4$ have odd factor $(q+1)/2>1$. They are outside Theorem 1. Its nonvanishing method also covers examples with arbitrarily many binary zeros at fixed $r=3$, outside (1). Our argument uses no assumption of a group action and does not rely on that submission.

## 2. Keeping the calculation uniform in the order

Write $q(S)$ for the number of columns of $C$ containing a one in every row of $S$, for nonempty $S$. The row and column weights are $n/2$, and the intersection weight of two different rows or two different columns is $n/4$. Include the zero row and column of the full binary matrix when convenient. This leaves every nonempty intersection among the original indices unchanged.

For a sorted list $t=(t_1,\ldots,t_b)$ of positive integers, put $s=\sum t_i$ and let $A_t$ be the sum of $\prod_i q(S_i)$ over unordered families of disjoint subsets of the nonzero-index rows, with sizes given by $t$. Expand the permanent of the all-ones matrix minus twice the full binary matrix by selected rows. For $s$ selected rows the unselected rows contribute $(n-s)!$. To enforce distinct selected columns, apply partition inversion on the rows. Each block of size $j$ forces a common column and gives $(-1)^{j-1}(j-1)!$. This gives Fimeyer’s expansion in the normalization used here:
\[
 P=\frac n2+\sum_{t:\ 1\le s\le n-1}
 \frac{(-1)^b\,2^{s-1}(n-s)!}{(n-1)!}\prod_i(t_i-1)!\ A_t .          \tag{3}
\]
All modular estimates on rational terms below use the 2-adic valuation, even before integrality has been proved.

Put $c(j)=v((j-1)!)$, augmented by $r-1$ for $j=1$ or $r-2$ for $j=2$, using $q$ on these sizes. Then $c(j)\ge j/4$ for all $j\ge1$. For $j\ge3$ this follows already by counting the even factors in $(j-1)!$. A term in (3) has valuation at least
\[
 s_2(n-1)-s_2(n-s)+\sum_i c(t_i).                                  \tag{4}
\]
If $s>2^r$, the first difference is at least $r-z(n)$, since $s_2(n-1)=s_2(n)+r-1$ and $s_2(n-s)\le l-1$ for the bit length $l$ of $n$. Thus (1) makes (4) at least $Q$. For $s\le2^r$, subtraction of $s-1$ from $n-1$ merely clears the corresponding ones in its last $r$ bits. The difference in (4) is $s_2(s-1)$.

### One and two blocks

For $b\ge2$, a size one or two suffices to discard the term modulo $2^Q$, by (4) and the cost of at least one other block. For one block, $A_{(j)}=(n-1)\binom{n/2}{j}$. The terms $j=1,2$ have valuation $r-1$ and cancel modulo $2^r$. For $j\ge3$ with $j\le 2^r$ the valuation is at least $j-1+r-1-v(j)\ge r$. Here we used $v\binom{a}{j}\ge v(a)-v(j)$, also valid for a zero binomial coefficient.

For two blocks of sizes $a,b\ge3$ (here $b$ denotes a size), assume
$D=s_2(a+b-1)+v((a-1)!)+v((b-1)!)<Q$. Otherwise (4) suffices. In particular $a,b\le8$. Count ordered columns first, dividing by two at the end if $a=b$. The same-column contribution to $A_{(a,b)}$ before this division is
\[
 (n-1)\binom{n/2}{a+b}\binom{a+b}{a}.
\]
Its valuation after division is at least $r-2-v(a+b)$, and $D\ge v(a+b)+2$. For distinct columns the count before division, by inclusion-exclusion on common selected rows, is
\[
 (n-1)(n-2)\sum_{j=0}^{\min(a,b)}(-1)^j
 \binom{n/4}{j}\binom{n/2-j}{a-j}\binom{n/2-j}{b-j}.
\]
The even factor $n-2$ pays for the possible division. At $j=0$ one binomial gives at least $r-1-v(a)$ and $D\ge1+v(a)$. For $j\ge1$ the first gives at least $r-2-v(j)$ and $D\ge2+v(j)$. To see the last two bounds, if a size is at least five then $D\ge5$ and the relevant valuations are at most three, since $a+b=16$ would force $a=b=8$ and $D=12$. For sizes three and four the only pairs to inspect are $(3,3),(3,4),(4,4)$ with $D=4,4,5$. This proves the required cancellation.

### At least three blocks

It remains to sum the patterns
\[
 b\ge3,\qquad t_i\ge3,\qquad
 D=s_2(s-1)+\sum_i v((t_i-1)!)<Q.                                  \tag{5}
\]
We have $b\le Q-2$, $t_i\le8$, $s\le4(Q-2)\le28$. There are no patterns for $Q=3,4$. Moreover $s\le2^r$ always holds here. In (3) replace $\prod_{j=1}^{s-1}(n-j)$ in the denominator by $(-1)^{s-1}(s-1)!$. The ratio differs from one by a multiple of $2^{r-\lfloor\log_2(s-1)\rfloor}$. This gives enough precision because $D\ge4\ge\lfloor\log_2(s-1)\rfloor$. The factor $A_t$ is integral. This replacement must precede any division into rational graph coefficients.


## 3. The finite identity used in (2)

We give the verification algorithm and its complete implementation in [check.py](check.py). It needs no matrices, external tables, or floating-point arithmetic. The slot expansion and the use of graph automorphisms follow [Fimeyer, §2](https://github.com/AlexisFimeyer/wanless-counterexample/blob/64c4b7b6f40a51be21ed44c43f501658f891de36/paper/wanless-counterexample.tex). Here they apply at several precisions with a single formula for the scalar and a test valid for every admissible $n$.

Let $m_j$ be the multiplicity of $j$ in $t$. Attach $t_i$ distinct slots to column vertex $i$. Choose an arbitrary column for each vertex. Each slot must receive a row incident in $C$ to that column. Forcing all rows distinct counts the desired terms with multiplicity $\prod_i t_i!\prod_j m_j!$. By partition inversion on the slots,
\[
 A_t=\frac{\sum_\pi\mu(\pi)\operatorname{hom}(G_\pi,C)}
 {\prod_i t_i!\prod_j m_j!},
 \quad
 \mu(\pi)=\prod_{U\in\pi}(-1)^{|U|-1}(|U|-1)!.
\]
Every block is one row vertex of $G_\pi$, adjacent to the column vertices whose slots it contains. Repeated edges are suppressed because $C$ is binary. All graph maps preserve the sides. After the replacement in §2, the scalar outside the numerator sum is
\[
 u_t=\frac{(-1)^{b+s-1}2^{s-1}}
 {(s-1)!\prod_i t_i\prod_j m_j!}.
\]
Thus the numerator needs $M_t=Q-v(u_t)$ bits. These are positive integers at most 19 in (5). The code keeps the entire denominator, aligns the scalars at $M_*=\max M_t$ by multiplying the sum by $2^{M_*-Q}$, and uses residues modulo $2^{M_*}$.

Here are details of the finite calculation so the precision and the scope of the enumeration can be checked.

1. A graph is specified by $b$ and a multiset of binary row masks. Each mask records the neighbours of one row, with column 0 in its low bit. For a residual slot vector $a$, select a particular remaining slot in any nonempty colour $i$. For a block containing it let $x$ give the counts of each colour, $h=\sum x_j$. There are $\prod_j\binom{a_j-[j=i]}{x_j-[j=i]}$ choices. Multiply this by $(-1)^{h-1}(h-1)!$, append the support of $x$, and recurse on $a-x$. This visits each labelled partition exactly once with its weight. The empty case contributes 1. The code stores multiplicities as base-32 digits, since $s\le28$.
2. Put $l=Q-2$. For a graph with $u$ row and $w$ column vertices of degrees at most two, $2^{l\max(u,w)}$ divides its homomorphism count. Indeed, fixing the other side gives independent factors $n/2$ or $n/4$ on that side. Coincident labels on two neighbours give $n/2$. There are no isolated vertices. Apply this argument separately on each side and take the larger exponent.
3. Insert $2^l$ in the scalar of each small row during recursion. For a fixed mask multiset this weights every summand identically. Reduce the remaining precision by the valuation of each multiplier. Every block now costs at least $h/4$ bits, so the cutoff in the code is valid. After summation one can discard a weighted coefficient $c$ if $v(c)+l\max(0,w-u)\ge M_t$. The program verifies that every coefficient left has $u=w=0$. Thus the inserted factors are only used to certify discarded terms.
4. Identify masks under column permutations and row reordering, and accumulate the scaled coefficients. After dropping a common power of two, let $p$ be the remaining precision. The computation gives $p\le Q-2$. To convert the table to injective counts, use
\[
 I(G)=\sum_{\pi,\rho}\mu(\pi)\mu(\rho)\operatorname{hom}(G/(\pi,\rho),C),
\]
where the partitions are on the two sides, separately. Solve for the discrete-partition term, processing larger graphs first. A proper quotient is smaller, and any quotient with degree one or two contributes zero modulo $2^p$. Finally $I(G)$ is the number of injective maps. The side-preserving automorphism group acts freely on these maps. Its order is the number of column permutations preserving the row multiset times the product of the factorials of the multiplicities of equal rows. Multiply by this order to obtain coefficients for counts of unlabelled copies.

The entire output is in [checks.txt](checks.txt). The fourth column below counts the retained mask multisets before combining isomorphic graphs, summed over patterns.

| $Q$ | Patterns | $M_*$ | Retained | Homomorphism terms | $p$ | Surviving coefficients modulo $2^p$ |
|---|---:|---:|---:|---:|---:|---|
| 5 | 1 | 5 | 0 | 0 | 0 | none |
| 6 | 3 | 9 | 3 | 1 | 1 | none |
| 7 | 6 | 12 | 8 | 2 | 1 | none |
| 8 | 16 | 17 | 482 | 6 | 2 | none |
| 9 | 30 | 19 | 2493 | 12 | 4 | $8,8$ |

For $Q=9$ the two graphs are $(3;7,7,7)$ and $(4;7,11,13,14)$. Write $X$ for the count of all-one $3\times3$ submatrices and $Y$ for the count of copies of $K_{4,4}$ minus a perfect matching, allowing additional edges. Reversing the scaling gives $2^{Q-p}8(X+Y)=2^8(X+Y)$ modulo $2^9$. The next section identifies this bit in a form that can be propagated without a computation growing with the order.

## 4. A triple formula for the bit

Write $t_{ijk}=q(\{i,j,k\})$ for distinct indices, $p_{ijk}=t_{ijk}\bmod2$ with values zero or one, and set $p=0$ on repeats. Since one- and two-row intersection weights are even, the same parity formula using the product of the three row indicators holds also on repeats.

For any four distinct rows, let $q$ denote the four-row intersection size and let $t_1,\ldots,t_4$ denote the four triple sizes. The crown requires a distinct column for each of the four triples. The intersection of any two or more of their candidate sets has size $q$. Partition inversion on four objects gives the number of choices as
\[
 e_4(t)-q e_2(t)+2q e_1(t)+3q^2-6q,
\]
where $e_i$ are the elementary symmetric functions. The missing-edge matching is part of a copy, so this counts $Y$ after summing over unordered row quartets. Modulo two the first term gives $F$, and the pure $q$ term sums to zero by $(n-1)\binom{n/2}{4}\equiv0$ for $r\ge9$.

For each row pair $i<j$ and column $a$ with $C_{ia}C_{ja}=1$, put $d_{ija}=\sum_h C_{ha}p_{ijh}$. This is even, since modulo two it is
\[
 \sum_b C_{ib} C_{jb} \sum_h C_{ha} C_{hb}=0.
\]
Two distinct triples on a quartet share a unique row pair. Hence the mixed term $q e_2$ sums modulo two to
\[
 \sum_{i<j,a:\ C_{ia}C_{ja}=1}\binom{d_{ija}}2
 \equiv \frac12\sum_{i<j,a:\ C_{ia}C_{ja}=1}d_{ija}
 =\frac32\sum_{i<j<h}p_{ijh}t_{ijh}.
\]
In particular $E$ is even. Also $X=\sum\binom{t_{ijh}}3$ is congruent to $\sum_{t\ \mathrm{odd}}(t-1)/2$. Adding the two half sums gives $2\sum_{t\ \mathrm{odd}}t-E/2$. Consequently $X+Y\equiv F+E/2$, proving (2).


## 5. Propagating a nonzero leading bit

### A finite seed

We give a deterministic recipe for four normalized sign matrices $A,B,C_0,D$ of order 32. The subscript on $C_0$ distinguishes this sign matrix from the binary core in §1. Number rows and columns from zero. Start with $D_{ij}=(-1)^{i\cdot j}$ for five-bit vectors. An instruction $(i,j,k,l,w)$ changes the signs of rows $i,j,k,l$ at precisely the columns where
\[
 [H_i\ne H_j]+2[H_i\ne H_k]=w
\]
using the entries in that column at the start of the instruction. Use these lists in order:
~~~text
R = (1,13,23,27,3) (2,11,21,28,3) (5,10,16,31,3) (3,4,8,15,2)
S = (6,11,23,26,3) (13,14,17,18,1) (4,9,21,24,2) (2,15,19,30,1)
    (4,7,24,27,3) (5,21,22,23,3) (5,11,23,25,1) (5,10,18,30,1)
    (5,9,10,23,2) (4,5,22,24,1)
~~~
Set $B=R(D)$, $C_0=S(D^t)^t$ and $A=S(B^t)^t$. A direct finite check of all row inner products in [crosscheck.py](crosscheck.py) verifies
\[
 A,B,C_0,D\in\mathcal H_{32},\qquad AC_0^t=BD^t.                   \tag{6}
\]
These are all the seed identities needed. The construction uses closed-quadruple switching, as in the example generation of Fimeyer. The instructions and the use of two compatible pairs are given here so that (6) can be checked without any search or assumption about a switching algorithm.

### Any normalized tail

Take any normalized $W\in\mathcal H_L$ with $8\mid L$. Use $32\times32$ blocks indexed by $u,v=0,\ldots,L-1$. Define
\[
 H_{uv}=W_{uv}\begin{cases}
 A&u=v=0,\\
 B&u=0,\ v\ne0,\\
 C_0&u\ne0,\ v=0,\\
 D&u,v\ne0.
 \end{cases}                                                      \tag{7}
\]
This is normalized. Within a block row the Gram matrix is $32L I$. Two distinct nonzero block rows have cross Gram zero by orthogonality of $W$ and (6). Between the zero block row and a nonzero one the cross Gram is $AC_0^t-BD^t=0$. This proves the Hadamard condition.

For parity computations encode signs by bits, $+1\mapsto0$, $-1\mapsto1$. Binary addition encodes sign multiplication. Give row $(u,i)$ type $i$ if $u=0$ and type $32+i$ otherwise. The 64 type strings of length 64 are the binary rows of
\[
 \begin{pmatrix} A&B\\ C_0&D \end{pmatrix}
\]
with no tail sign. For any three rows of (7), their triple intersection parity equals that of their three type strings. Indeed, at $v=0$ all tail bits are zero. At $v>0$ multiply out the three sums of a seed bit and a tail bit over $\mathbb F_2$. Terms with one or two tail bits sum to zero over $v>0$ by even single and double intersection weights in $W$, including repeats or the zero row. A term with three tail bits occurs 32 times. The term with no tail bit occurs $L-1$ times, an odd number. This proves the assertion without any assumption on triple intersections of $W$.

Repeated types have triple parity zero. This follows by the same identity applied with a repeated representative row and the even pair and single weights in $H$. The zero row also contributes no triple. Count triples and complete four-sets of different types by the number of types in $32,\ldots,63$. Directly testing the $\binom{64}{3}$ and $\binom{64}{4}$ subsets gives the two coefficient lists in [crosscheck.py](crosscheck.py). With $x=L-1$ the counts in the actual matrix are therefore
\[
 \begin{aligned}
 E&=1592+4472x+4040x^2+1152x^3,\\
 F&=787+2682x+3232x^2+1580x^3+240x^4.
 \end{aligned}
\]
Each type in the second half has multiplicity $x$, and all others have multiplicity one. As $x\equiv-1\pmod4$, $E\equiv8\equiv0\pmod4$ and $F$ is odd. Thus $J(H)=1$ whenever we use (2).

### Sharpness

If $32\mid L$ and $n=32L$ satisfies (1), then $r\ge10$ and (7) achieves
\[
 v(\operatorname{per}H)=n-s_2(n-1)+8.
\]
By (2) this is a minimum over the entire order. For $n=2^k$, $k\ge10$, take $W$ to be the Sylvester matrix of order $2^{k-5}$. Condition (1) holds since $z(n)=k=r$. As $s_2(n-1)=k$, the minimum is $n-k+8$.

For $3\le k\le8$ formula (2) gives $n-1$ for every matrix. At $k=9$ it gives the lower bound $n-1$, and the Sylvester matrix has $J=0$ because its triple counts solve three binary linear equations in nine variables, giving an even number of solutions including the inconsistent case. Thus it attains $n-1$. At $k=2$ normalization leaves the three distinct weight-two rows of length three in the core, uniquely up to permutations, with permanent of the full matrix of absolute value 8. This proves Theorem 1.

At order 512, (7) gives $J=1$, so only divisibility by $2^{512}$ follows for that particular construction. The change in the constant term between 512 and 1024 is essential. The general problem of complete suppression in PC-14424 remains open.

