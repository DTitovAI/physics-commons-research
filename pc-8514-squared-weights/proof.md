# A squared-weight bound for zeros on series-parallel graphs

## Statement and comparison

For a finite loopless graph without a $K_4$ minor take complex edge weights $v_e$ with $|1+v_e|\le1$. Use the multivariate random-cluster polynomial

$$ Z_G(q,\mathbf v)=\sum_{A\subseteq E}q^{k(V,A)}\prod_{e\in A}v_e, $$

where isolated vertices count as components. Replace each parallel bundle by one edge of weight $w=\prod_e(1+v_e)-1$. This preserves $Z$ and the disk condition, as is immediate by collecting all nonempty subsets of a bundle. Write $v_e$ for the resulting weights on the simple graph. Set

$$ D=\max_{x}\sum_{e\ni x}|v_e|^2,\qquad m=\max_e|v_e|\le\min(2,\sqrt D), $$

taking empty maxima as zero.

**Theorem.** For every $\gamma>0$, all zeros obey

$$ |q|\le R=2m+\gamma^{-1}+\tfrac52(\exp(\gamma D)-1). \tag{1} $$

As $D\to\infty$ the optimized upper bound is at most $(1+o(1))D/\log D$ with sharp leading constant. At $D\downarrow0$ it is $O(\sqrt D)$. For every fixed $p>2$ there is no finite radius depending only on $\max_x\sum_{e\ni x}|v_e|^p$, even for simple graphs with real weights in $[-1,0]$. Computing $D$ before the bundle reduction would also be false.

At $v=-1$, the polynomial is chromatic. This gives another proof of the bound asked in PC-8514. **Le's [Theorem A](https://hexagonmath.org/pdf/2612.06838v2) already answers that question**, with a better finite-degree constant, sharp asymptotics, and its own extensions to edge weights. We use the idea of grading an estimate at both terminals, as in that work. Here the degree parameter is the sum of squared magnitudes after parallel reduction and the entire disk is allowed. [Sokal, Corollary 5.5](https://arxiv.org/abs/cond-mat/9904146) gives a general graph bound in terms of the incident sum of absolute weights. These parameters can diverge while $D$ remains one, e.g. on $K_{2,n}$ with each weight $-1/\sqrt n$.

## 1. Boundary reduction

For positive integer $q$ the sum over spin colourings with factors $1+v_e[\sigma_x=\sigma_y]$ equals $Z$ by expansion. A two-terminal network with fixed terminal spins has weight $A+B[\sigma_s=\sigma_t]$. The recursions for $(A,B)$ are polynomial identities, valid for all complex $q$ by continuation from integers $q\ge2$. When $A\ne0$, put $u=B/A$. A single edge gives $(A,u)=(1,v)$. Direct multiplication for a parallel join and summing the shared spin for a series join give

$$
\begin{aligned}
 A_{\parallel}&=A_1 A_2,&1+u_{\parallel}&=(1+u_1)(1+u_2),\\
 A_s&=A_1 A_2(q+u_1+u_2),&u_s&=\frac{u_1 u_2}{q+u_1+u_2}.
\end{aligned} \tag{2}
$$

The free polynomial is $qA(q+u)$. We will maintain all necessary nonvanishing assertions, so removable singularities cannot mask zeros.

## 2. The estimate

Fix $|q|>R$ and $F(t)=\exp(\gamma t)-1$. For nonnegative arguments,

$$ F(x+y)=F(x)+F(y)+F(x)F(y),\qquad F(x)\ge\gamma x. $$

For a subexpression of a two-terminal construction, let $a,b$ be its terminal sums of squared weights of its **original simple edges**. Put $w$ equal to its direct terminal edge weight or zero if absent. Simplicity gives at most one direct edge. We prove simultaneously $A\ne0$ and

$$ 1+u=(1+w)(1+h),\qquad
 |h|\le\sqrt{F(a-|w|^2)F(b-|w|^2)}. \tag{3} $$

This statement needs no division by $1+w$, even at $w=-1$. It holds with $h=0$ on a single edge.

For parallel composition at most one branch has a direct edge. Take $h=h_1+h_2+h_1h_2$. Write $a'_i,b'_i$ for the budgets with direct edge removed. By the triangle inequality $|h|$ is at most the scalar product of the vectors

$$ \left(\sqrt{F(a'_1)},\sqrt{F(a'_2)},\sqrt{F(a'_1)F(a'_2)}\right) $$

and its $b'$ counterpart. Their squared lengths are $F(a'_1+a'_2)$ and $F(b'_1+b'_2)$. This gives (3) by Cauchy–Schwarz, and $A$ is nonzero by (2).

Two consequences of (3) for the children are

$$ |u|\le m+F(D),\qquad |u|\le \sqrt{F(a)(\gamma^{-1}+F(b))}. \tag{4} $$

Indeed $|u|\le |w|+|h|$ by $|1+w|\le1$. For the second bound put $t=|w|^2$ and use

$$
\sqrt{F(t)/\gamma}+\sqrt{F(a-t)F(b-t)}
\le\sqrt{(F(t)+F(a-t))(\gamma^{-1}+F(b-t))}.
$$

This step pays for the direct edge while retaining a square-root factor at the other terminal. The same estimate holds with $a,b$ exchanged.

For a series join with child budgets $(a,x)$ and $(y,b)$, the original edge sets at the join are disjoint, so $x+y\le D$. There is no direct edge at the new terminals. By (4),

$$
\begin{aligned}
 |u_1u_2|
 &\le\sqrt{F(a)F(b)}\sqrt{(\gamma^{-1}+F(x))(\gamma^{-1}+F(y))}\\
 &\le\sqrt{F(a)F(b)}(\gamma^{-1}+F(D)/2).
\end{aligned}
$$

Here the geometric mean is bounded by the arithmetic mean and $F(x)+F(y)\le F(D)$. The denominator in (2) has magnitude at least $|q|-2m-2F(D)>\gamma^{-1}+F(D)/2$. This proves $A_s\ne0$ and (3) with $h=u_s$. The induction is complete.

At the top $|q|>m+F(D)\ge|u|$, giving $Z\ne0$. By [Royle and Sokal, Theorem 3.3](https://arxiv.org/abs/1307.1721), every nonseparable loopless block with an edge and no $K_4$ minor has a two-terminal construction. Each subexpression is a subgraph of the simple graph, since the terminal joins do not identify two vertices within one child. Apply the same global bounds to all blocks, including bridges. One-vertex gluing gives $Z_{G_1\vee G_2}=Z_{G_1}Z_{G_2}/q$ by conditioning on the common spin. Isolated vertices contribute $q$, and disjoint union multiplies. All these operations preserve nonvanishing for $|q|>R$.

## 3. Consequences for the radius

If $D=0$ all edges have weight zero and the assertion is immediate. Otherwise $\gamma=D^{-1/2}$ gives the small-$D$ estimate. Its order is attained by one edge of weight $-\sqrt D$ for $0<D\le1$. For large $D$ take $\gamma=(\log D-2\log\log D)/D$. Then $F(D)=D/(\log D)^2-1$ and $\gamma^{-1}\sim D/\log D$.

For the original chromatic problem $m\le1$ and $D\le\Delta$ even if the initial graph had parallel edges. At $\Delta\ge2$ choose $\gamma=\log\Delta/(2\Delta)$. Thus

$$ |q-1|\le 3+2\Delta/\log\Delta+\tfrac52(\sqrt{\Delta}-1)
 < 6\Delta/\log\Delta. $$

For example, use $\sup_{x\ge1}(\log x)/x=1/e$ and $\sup_{x\ge1}(\log x)/\sqrt{x}=2/e$. This proves existence of a universal constant directly. Le gives $C=2$ for that question.

## 4. Necessity of the square and of bundle reduction

On $K_{2,n}$ with common real weight $v=v_n\in[-1,0)$, (2) or conditioning on the two high-degree vertices gives

$$ Z=q\big[(q+2v+v^2)^n+(q-1)(q+2v)^n\big]. $$

Suppose $L=nv^2\to\infty$. There is a zero with $|q|\sim L/\log L$. To see this put

$$ z=\log L-\log\log L+i\pi+s,\qquad q=L/z,\qquad |s|\le1. $$

All divisions are safe for large $n$ because $|z|\sim\log L$ uniformly. Dividing the bracket by $q(q+2v)^n$ gives

$$ H_n(s)=\frac{z}{L}\left(1+\frac{z/n}{1+2vz/L}\right)^n+1-\frac{z}{L}. $$

The exponent after taking the logarithm of the parenthesis and multiplying by $n$ is $z+O((\log L)^2/L+(\log L)^2/n)=z+o(1)$ uniformly, since $|v|\le1$ and $L\le n$. Hence $H_n\to 1-e^s$ uniformly. The latter has one simple zero in the unit disk and none on its boundary. Rouché's theorem gives the claimed zero.

* With $v=-1$ we recover sharp leading constant one, consistent with [Brown, Hickman, Sokal and Wagner, Corollary 5.2](https://arxiv.org/abs/math/0012033).
* With $v=-n^{-1/p}$ for any fixed $p>2$, the maximum incident $p$-sum is one for $n\ge2$ and $L=n^{1-2/p}\to\infty$. Thus even a bound at that single value is impossible. For $0<p\le2$, $|v|^2\le2^{2-p}|v|^p$ on the disk, so (1) does give a bound.
* Replace each edge of $K_{2,n}$ by $n$ parallel edges of weight $-1/n$. The raw maximum sum of squares is one for $n\ge2$. The combined weight is $(1-1/n)^n-1\to e^{-1}-1$, so the same argument gives unbounded roots. This explains the precise location of the simplicity hypothesis in (3).
