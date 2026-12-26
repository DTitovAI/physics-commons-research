# Linear order for translated chromatic factors

## 1. Result and comparison

Write $(q)_M=q(q-1)\cdots(q-M+1)$. For a monic polynomial
$f(z)=z^d+a_1z^{d-1}+\cdots+a_d$ in $\mathbb Z[z]$, put
$H(f)=\max(1,\max_{1\le i\le d}|a_i|^{1/i})$.

**Theorem.** Fix $d\ge1$. Given a bound $H\ge1$, one can choose a positive integer $n$, a graph with one distinguished vertex $v$, and a monic polynomial $W$ with only nonnegative integer roots, all uniformly for $H(f)\le H$. For each such $f$ one can set the edges at $v$ to obtain a simple graph $G_f$ with
$$
       P_{G_f}(q)=W(q) f(q-n),\qquad n+|V(G_f)|=O_d(H).
$$
Even the edges varied at $v$ all go to one fixed clique. Both orders are best possible in the worst case, even for realizing just one translated algebraic integer of degree $d$ by arbitrary graphs. The implicit constant depends on $d$. Height here is numerical, so linear order does not mean polynomial in the input bit length.

The shift question in PC-13963 is [Cameron and Morgan, Conjecture 1.1](https://arxiv.org/abs/1610.00424). See also [Bohn, §4](https://arxiv.org/abs/1103.1355) and [Delbourgo and Morgan, §1.1](https://ajc.maths.uq.edu.au/pdf/84/ajc_v84_p056.pdf). [Qin and Zhang, Corollary 9](https://arxiv.org/abs/2612.25865) already give existence. Their Lemma 10 uses conditional counts at a clique. [Khrulev, Chapter 7, especially §5.2](https://aixiv.online/pdf/2612.08528) gives a common one-vertex construction of order $O_d(H^2)$ with $W=(q)_M$ in two cliques and proves sharpness in that family. Here we retain uniformity and allow additional **integer** roots and more general graphs. This trade permits linear order. The proof below is self-contained.

## 2. Making all but one coefficient positive

Let $D=d+1$, $B=6^d$, $T=8B$, $U=2T^2B$. Take an integer $X\ge H$ chosen in Section 3 and $t=TX$. Write
$$
 f(y+3X)=\sum_{i=0}^d A_i y^{d-i},\qquad A_0=1
$$
and set $A_i=0$ for $i>d$. All roots of $f$ have modulus at most $2X$ by bounding the lower terms by a geometric sum. Each real linear factor after translation dominates $y+X$ coefficientwise. Each conjugate pair gives a quadratic dominating $(y+X)^2$, since $3X-\Re z\ge X$ for every root $z$. Absolute values of the translated roots are at most $5X$. Consequently
$$
 X^i\le A_i\le {d\choose i}(5X)^i\le B X^i\quad(0\le i\le d).
$$
With $c_r=A_{r+1}-2t A_r+t^2 A_{r-1}$ we have
$$
 \frac{(y-t)^2 f(y+3X)}{y^D}
 =y+(A_1-2t)+\sum_{r=1}^D c_r y^{-r},\qquad
 X^{r+1}\le c_r\le U X^{r+1}.                         \tag{1}
$$
Indeed the lower multiplier is at least $T^2-2TB$ and the upper at most $(1+T^2)B$. The double root at $t$ creates room to encode positive coefficients and leaves a negative constant in (1).

## 3. Integer encoding at a linear cost

We need nonnegative integers $h_{sj}$ satisfying
$$
 \sum_{s=1}^D\sum_{j=0}^J h_{sj}\big[(1+2^j/y)^s-1\big]=
 \sum_{r=1}^D c_r y^{-r}.                              \tag{2}
$$
Here is a uniform choice of capacities. Set $C=4D\,2^D U$, $K=2^J$ the smallest power of two at least $CX$. For type $(s,J)$ reserve $X$ slots and for each $(s,j)$ with $j<J$ reserve $2^s-1$. Denote these capacities by $p_{sj}$ and their sum by $P$.

Starting at $X=\lceil H\rceil$, double $X$ and recompute $J$ as needed until $P\le t$ and, for every $1\le r<D$,
$$
 \sum_{s=r+1}^D {s\choose r}
 \left(U X^{s+1} K^{r-s}+(2^s-1)\sum_{j<J,\,j\ge0}2^{jr}\right)
 \le \tfrac12 X^{r+1}.                                \tag{3}
$$
The first terms total at most $D2^D U X^{r+1}/C$. The other terms total $O_d(X^r)$ since $K<2CX$. Also $P=DX+O_d(\log(2X))$ and $T>D$. Thus the search terminates with $X=O_d(H)$.

Process $s=D,D-1,\ldots,1$. Subtract the contribution of all higher types to $c_s$, leaving $b_s$. Expand $b_s$ greedily in powers $2^{js}$ with largest power $K^s$. The quotient at that power is $h_{sJ}$, the lower digits are $h_{sj}$. To justify the recursion, higher types $a>s$ have top counts at most $U X^{a+1}/K^a$ and lower counts at most $2^a-1$. Their total already spent at power $s$ is bounded by (3) with $r=s$, hence $0<b_s\le U X^{s+1}$. At the first step nothing has been spent. The quotient is at most $U X^{s+1}/K^s\le X$ and the lower digits fit by construction. The current types affect no higher power. This proves (2).

## 4. A graph with a common cofactor

Set $u=K+P+3X+1$, $n=u-3X$, $M=u+P+2t$, and $y=q-u$. Use a core clique of order $M$, split into a permanent set of $u$ vertices, the $P$ marker vertices grouped by types, and a reserve of $2t$. Add an apex $v$. For every $(s,j)$ place $s$ disjoint cliques of size $k=2^j$. Join every vertex of each to $v$ and to exactly the same $u-k$ vertices of the core, namely all $p_{sj}$ markers of that type and $u-k-p_{sj}$ permanent vertices. This is feasible by the choice of $u$. Add no edges between these cliques.

Join $v$ to all permanent vertices and to all but $h_{sj}$ markers of each type. If $b$ markers in total are joined to $v$, also join $v$ to $2t-A_1-b$ reserve vertices. This number is between zero and $2t$ since $b\le P\le t$ and $A_1\le t$. The number of forbidden core colours at $v$ is exactly $u+2t-A_1$.

Count first for integer $q$ much larger than the graph. After colouring the core there are $y+A_1-2t$ choices at $v$. For any such choice, a branch clique of size $k$ normally has $(y+k-1)_k$ colourings, since it excludes $u-k$ colours and the colour at $v$. If the latter is already excluded, the count becomes $(y+k)_k$, a ratio of $1+k/y$. This occurs exactly for an available marker of the branch type, affecting its $s$ cliques together. The permanent colours are unavailable to $v$. Hence
$$
 P_{G_f}(q)=(q)_M \prod_{s,j}[(y+2^j-1)_{2^j}]^s
 \left(y+A_1-2t+\sum_{s,j}h_{sj}[(1+2^j/y)^s-1]\right).
$$
By (1)–(2) this gives the asserted factorization, with
$$
 W(q)=(q)_M(y-t)^2 y^{-D}\prod_{s,j}[(y+2^j-1)_{2^j}]^s .
$$
The product has at least $D$ factors $y$ already from type $(D,0)$. After cancellation every remaining root of $W$ is a nonnegative integer, as $u\ge K$. Equality on sufficiently large integers proves the polynomial identity at all complex inputs, including cancelled values. The order is exactly
$M+1+\sum_{s=1}^D s(2K-1)=O_d(H)$, as is $n$. In particular both the shift and the graph outside the variable edges are independent of the coefficients.

## 5. Necessity of linear growth

For positive integers $a$, the inputs $\pm a\,2^{1/d}$ have degree $d$ by Eisenstein for $z^d-2$ and invariance under nonzero rational rescaling. Their monic minimal polynomials have weighted height $a\,2^{1/d}$. The negative input needs a shift at least that large since no graph has a negative real chromatic root. Indeed $(-1)^{|V|}P_G(-x)>0$ for $x>0$ follows by deletion and contraction, starting with edgeless graphs. For the positive input, any positive shift gives a real root larger than the height. A graph of order $N$ has $P_G(q)>0$ on $q>N-1$ by summing $(q)_k$ over partitions into $k$ independent sets, including the singleton partition. Thus linear order is necessary. These are separate worst-case lower bounds.

## 6. Small construction on the two-clique obstruction

For $f(z)=z^2+a^2$ with $a\ge1$ integral, the example from Khrulev §5.2, the same counting idea needs only $4a+1$ vertices. Take a clique on $3a$ vertices split into $2a$ permanent vertices and $a$ markers. Add one clique on $a$ vertices complete to the markers and anticomplete to the permanent vertices. The apex sees the permanent vertices and the added clique only. With $y=q-2a$, the last factor from the apex is $y+a(a/y)$, giving
$$
 P(q)=(q)_{3a}\prod_{j=1}^{a-1}(q-2a+j)\big((q-2a)^2+a^2\big).
$$
The empty product for $a=1$ is 1. The quadratic obstruction for the stricter two-clique prescription is thus compatible with a linear construction for the root question.
