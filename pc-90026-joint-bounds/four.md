# Part II. Four stages of order three

Use (1)–(3) of [Part I](proof.md) and suppose $R=1971/500=3.942$ is feasible. Write $q=1/R$.

## 3. Equal weights on the reachable stages

The visit bound gives $m=4$, $p_i=R b_i\le1$. Take $L=.544$, $s=(R-2L)/4>L$. If some noninitial $c_i\le L$, the identity

$$
 R(1/3-s)=\sum_{i=2}^4 p_i c_i(c_i-2s)
$$

has right side at least $L(L-2s)-2s^2$, by using the minimum on $[0,L]$ for that node and the global minimum for the other two. This would imply
$R/3-L^2-(R-2L)^2/8\ge0$, which fails. Thus (3) yields
$1/6=b^TMc\ge L(1/2-3/R^2)>1/6$.

## 4. Unequal weights and two rank identities

Now $u=b-\beta\ne0$. The three vectors $\mathbf1,c,Ac$ are independent by the zero first row, the first positive node where $Ac$ still vanishes, and $b^TAc=1/6$. They are perpendicular to $u$ by the colored conditions, as are $Mc$ and $c^2$. Thus $m=4$ and these last two vectors are combinations of $c,Ac$ (evaluate their constant terms at stage one).

Let $j$ be the first positive node, $h=c_j$, $d=M_{jj}\ge0$. Evaluating at $j$ and then applying $b^T$ gives

$$
 Mc=d c+z Ac,\qquad z=1-3d,\qquad c^2=h c+(2-3h)Ac. \tag{4}
$$

The first identity and its output correction are from [Zhang, Section 2](https://github.com/ZZongzheng0918/pc-90026-imex-ssp-bounds/blob/v1.0.0/proof.md). In detail, with $e_*$ the output vector, $Ua=d a+z S a+(d/2)e_*$ since both output moments are $1/2$. Apply $R(I-B)$ and use (1). With $k=q+d$ this gives

$$
 a=k t+z D a+(Rd/2)e_* . \tag{5}
$$

At the first positive node, $d\le h=k t_j\le k$.

### 4.1. Nonnegative $z$

Here $0\le z\le1$. By strict triangularity in (5),
$c_2\le k$, $c_3\le L=k(1+z)$ and $c_4\le H=k(1+z+z^2)$.
The certificate below shows $L<2/3$. Thus
$$
 0<1/3-L/2\le b_4 c_4(c_4-L)
$$
by testing the quadrature, so $c_4>L$. The last column of the stage block $D_0$ vanishes, and (1) gives $D_{*,4}=R b_4$. Retaining the cost of that same transition in the output equation (5) yields
$$
 b_4(k+z c_4)\le q-d/2.
$$
On $x\ge L$, $x(x-L)/(k+zx)$ is increasing, since its derivative has numerator $k(2x-L)+zx^2$. Consequently feasibility requires
$$
 (1/3-L/2)(k+zH)\le(q-d/2)H(H-L). \tag{6}
$$

Here and below the polynomial comparisons use rational data. For (6), substitute $d=(1-z)/3$. For both $2/3-L$ and the left side minus the right side of (6), use each of the 16 intervals $[i/16,(i+1)/16]$. For a polynomial $P$ of degree $m$ the coefficients of

$$
 (1+x)^m P\left(\frac{i+(i+1)x}{16(1+x)}\right)
$$

are all strictly positive on each such test, as verified by [direct expansion](verify.py). Nonnegative $x$ and the leading coefficient cover the closed interval. This rules out (6).

### 4.2. Negative $z$ and the output budget

Put $t_0=t_*$, $X=d_*^Tc$. Since every internal node is at most $k$ by (5), $X\le k t_0$, and $1=q t_0+(Ba)_*\le(q+k)t_0$ by (1). If $1/3<d\le2/3$, then

$$
 1=k t_0+z X+Rd/2
 \ge (2-3d)k/(q+k)+Rd/2>1 ,
$$

using $k/(q+k)>1/2$ and $R>3$.

For $d>2/3$, the nonnegative row $d_*^T$ is dominated by $R b^T$ by (1). Splitting the weighted centered moment of $c$ under $R b$ between $d_*$ and its complement gives

$$
 (X-t_0/2)^2\left(\frac1{t_0}+\frac1{R-t_0}\right)
 \le R/12 .
$$

This is Cauchy–Schwarz on the two parts. Thus
$$
 X\le t_0/2+\sqrt{t_0(R-t_0)/12}
 \le (2t_0+1)/3 .
$$

For the second inequality enlarge $R$ to 4, then square the nonnegative sides after subtracting $t_0/2$. The difference of squares is $(1-t_0)^2/9$. Since $z<0$, (5) requires

$$
 1\ge 1/3+(R/2-1)d+(q+2/3-d)t_0 . \tag{7}
$$

For $2/3<d\le q+2/3$, we have $t_0\ge1/(2q+d)>1/2$. Substituting $1/2$ for $t_0$ on the right of (7) gives an increasing affine function of $d$ already greater than one at $2/3$. When $d>q+2/3$, substitute the upper bound $t_0\le1$ in the negative term instead. This forces

$$
 d\ge q/(2-R/2)>8.7 . \tag{8}
$$

### 4.3. Test at the smallest positive node

Let $\lambda=3d-1$, $p=3h-2$, $b_0=2d-h$, all positive under (8). The two rank identities (4) imply, at any positive node $x=c_i$,

$$
 (Ac)_i=\frac{x(h-x)}p,\qquad
 (Mc)_i=\frac{x(\lambda x-b_0)}p . \tag{9}
$$

Now take $x$ to be the **smallest** positive node. We have $x\le2/3$ by $b^T c^2/b^T c=2/3$. Equation (5) gives the componentwise comparison
$$
 D_0 c\le \frac{k-x}{\lambda x}\,c .
$$
Indeed at a positive node $y$ the left entry is at most $(k-y)/\lambda$, and $(k-y)/y$ decreases with $y$. At a zero node the row of $A$ is zero, hence so is the row of $D_0$ by (1).

Apply the nonnegative matrix $q I+M$ to this comparison. This includes the diagonal contribution at the minimizing node as well as all earlier nodes. By (1) and (9),

$$
 \frac{x(h-x)}p=(Ac)_i
 \le\left(q+\frac{\lambda x-b_0}p\right)\frac{k-x}{\lambda}.
$$

Rearrangement yields
$$
 (b_0-pq)(k-x)\le\lambda x(k-h).
$$
Now $b_0-pq\ge(1-3q)k$ by $h\le k$, while $\lambda(k-h)\le 3qk$ since $h\ge d$. Therefore $(1-3q)(k-x)\le3q x$, or $x\ge(1-3q)k>2$, a contradiction. This completes the four-stage proof including vanishing weights and repeated nodes.
