# A first-column obstruction and two upper bounds for joint SSP coefficients

Denis Titov · Independent researcher · PC-90026 · written partial result

For [Walter Lehn's problem, part (b)(ii)](https://github.com/OpenRSI-Foundation/physics-commons/issues/627), I obtain, for every $K>0$ with $\alpha=K/(1+K)$,

$$
 C_K^*(4,3)\le \frac{1971}{500}\alpha,\qquad
 C_K^*(5,4)\le \frac{237}{50}\alpha.
$$

At $K=1/10$ these are $1971/5500$ and $237/550$. All decimals in the proofs are exact rationals. I use the transition construction, rank reductions and visit argument of [Zongzheng Zhang, Sections 1–3](https://github.com/ZZongzheng0918/pc-90026-imex-ssp-bounds/blob/v1.0.0/proof.md). [21iridescent's proof, Section 3](https://github.com/21iridescent/pc-90026-imex-ssp/blob/be649284ed5bd693313ef124109b4800bf3cfc53/proof.md) used node concentration and consecutive visits. The new ingredients here are the entry bound (2), the output budget and second-positive-node argument of [Part II](four.md), and the cubic test followed by a weighted first-column test below. We give the reductions explicitly.

## 1. Common reductions

Use the problem's augmented explicit and implicit matrices $S,\widetilde S$ including the output row $*$ and zero output column. Write $A,T$ for the stage blocks and $b,\beta$ for the respective weights (as columns). Let $U=\alpha S+(1-\alpha)\widetilde S$ with stage block $M$ and weights $w$. Fix any admissible positive joint radius $r$ and put $R=r/\alpha$. Define

$$
 G=I+RU,\quad B=I-G^{-1},\quad D=RG^{-1}S,\quad t=B\mathbf1.
$$

The defining signs give $0\le\alpha D\le B$, $t\le\mathbf1$. The lower triangular $B$ has diagonal strictly below one by invertibility of $I-B$. Thus $G=\sum_{j\ge0} B^j\ge0$, and both original matrices are nonnegative by the defining inequalities. The triangular $D$ has zero diagonal.

Feasibility descends to any factor $0<q<1$, since $I+qRU=G[I-(1-q)B]$ and the bracket has nonnegative inverse. Thus it suffices to rule out each stated endpoint itself, with the resulting non-strict upper bound for the supremum.

Retain just the $m$ stages reachable from the output by positive $B$ edges. These have $w_i>0$ since $G_{*i}=R w_i$. The other stages affect no retained row in either tableau, by the nonnegative series for $G$ and the two nonnegative parts of $B$. The colored bushy conditions give $w^T(A\mathbf1-T\mathbf1)^{\circ2}=0$, so on the retained stages
$c=A\mathbf1=T\mathbf1$. In particular $c_1=0$ and the first row of $M$ vanishes. Put $a=(c^T,1)^T$. Since $a=S\mathbf1=U\mathbf1$, we have

$$
 D\mathbf1=t,\quad a=t/R+B a,\qquad
 A=(I/R+M)D_0,\qquad R b^T=d_*^T+R w^TD_0, \tag{1}
$$

where $D_0$ is the stage block of $D$ and $d_*^T$ its restricted output row. Here $D$ is strictly lower triangular and substochastic. Its first row is zero. Taking row sums in the third identity gives

$$
 \boxed{\quad M_{i1}\le\sum_j M_{ij}(1-t_j)=t_i/R\le 1/R .\quad} \tag{2}
$$

Consequently, if all nodes from 2 on are at least $L>0$,

$$
 (Mc)_i\ge L(c_i-1/R)\quad(i\ge2). \tag{3}
$$

The same bound holds at a particular row using the minimum over its noninitial predecessors and itself.

**Visit bound (Zhang).** If $(w-b)^TD_0=0$, (1) yields
$R b^T=d_*^T(I-D_0)^{-1}$. This row counts the expected visits of a walk using $D$, with each row deficit terminating the walk. Each index can be visited at most once, so $R b_i\le1$, $R\le m$. This applies in particular for equal weights.

For order four and $m\le5$ the same visit bound is unconditional. In fact $V=\operatorname{span}\{\mathbf1,c,c^2,Ac\}$ has dimension four. The moments $b^Tc^j=1/(j+1)$ for $j=1,2,3$ preclude only one distinct positive node. If $Ac$ were quadratic in $c$, its constant would vanish at stage one. The equations $b^TAc=1/6$ and $b^T(c\circ Ac)=1/8$ would uniquely force $Ac=c^2/2$ (determinant $1/72$), impossible at the first positive node. With $u=b-\beta$, the rows $u^T,u^TA,u^TM$ annihilate $V$ by the colored conditions through order four. If $u\ne0$ the annihilator is one-dimensional, so $u^TA=0$ by nilpotence and $u^TM$ is a multiple of $u^T$. Inverting $I/R+M$ preserves this eigenline. Hence $u^TD_0=0$ by (1), as required.

## 2. Five stages of order four

Suppose $R=237/50=4.74$ is feasible. All five stages remain. Put $p_i=R b_i\le1$. In particular $p_i\ge R-4>0$ and

$$
 \sum_{i=2}^5 p_i c_i^j=R/(j+1)\quad(1\le j\le3).
$$

### 2.1. Bracketing the largest node

Write $H=\max_i c_i$. At $q=.47$ the quadratic test gives

$$
 1/4-2q/3+q^2/2
 =\sum b_i c_i(c_i-q)^2
 \le H(1/3-q+4q^2/R).
$$

The factor on the right is positive and the ratio gives $H>.947$. For the upper bound, the term at a largest node vanishes in $\sum p_i c_i(c_i-H)$. Each of the other three noninitial terms is at least $-H^2/4$. Hence

$$
 R/3-RH/2+3H^2/4\ge0 .
$$

The left polynomial is negative at $.956$ and at $1.5$, hence throughout that interval by convexity. And $p_i H^3\le R/4$ at a maximizing index excludes $H\ge1.5$. Thus $H<.956$.

### 2.2. A cubic test excluding any small node after stage one

Set $u=.493$, $v=.9515$, $L=.4296$ and

$$
 g(x)=x^3/3-(u+v)x^2/2+uvx .
$$

The derivative is $(x-u)(x-v)$. The maximum on $[0,.956]$ is $g(u)$, and on $[.947,.956]$ it is $G_H=\max(g(.947),g(.956))$. Both bounds are positive. If one of the four noninitial nodes were at most $L$, it would be different from a maximizing node. Counting one small, one largest and two other nodes with $p_i\le1$ yields

$$
 R(1/12-(u+v)/6+uv/2)=\sum p_i g(c_i)
 \le g(L)+G_H+2g(u).
$$

The left side exceeds the right by more than $1/100000$, an exact rational comparison. Thus all four noninitial nodes exceed $L$.

### 2.3. Weighting by distance from the largest node

The combined matrix also satisfies $b^T M c=1/6$ and $b^T(c\circ Mc)=1/8$ by multilinearity. Apply (3) only from stage two on, with nonnegative factors $H-c_i$. This gives

$$
 \frac H6-\frac18
 =\sum b_i(H-c_i)(Mc)_i
 \ge L\left(\frac H2-\frac13-\frac{4H}{R^2}+\frac1{2R}\right).
$$

Indeed $\sum_{i\ge2} b_i\le4/R$. But the right side minus the left is affine in $H$ and greater than $1/100000$ at both $.947$ and $.956$. This contradiction covers every location of the largest node, including ties.

[Part II](four.md) proves the four-stage assertion. The accompanying [rational check](verify.py) reproduces every numerical sign test.
