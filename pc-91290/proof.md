# A kernel compression bound for the concurrence gap of indistinguishable spin pairs

## 1. Result

For [PC-91290](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91290), assume the exact Pauli data, powers in $[1/3,2/3]$ and both ranks at most three. Then
$$
 \boxed{\ |C(\rho)-C(\rho')|<69/200=0.345.\ } \tag{1}
$$
There is also a restricted answer to the question at $1/3$. Order the states in decreasing concurrence. If the gap is positive, name the particles so that $p=\alpha/\alpha'<1<q=\beta/\beta'$. When $p\ge27/50$ the gap is strictly less than $333/1000$. Thus any violation needs an increase of the analyzing power on one side by a factor greater than $50/27$.

Zhang and Cui [1] give the interval $(0.32967353,0.49)$ for the maximum, and settle the pure and parity-block restrictions. The new estimates retain the kernel's spin-flip overlap both in a two-dimensional compression and in the third spectral product. Below, two finite integer checks complete the proofs. The entire interval $1/2\le p<27/50$ is included in (1). The question at $1/3$ in that interval remains open.

## 2. Starting relations

Use $A=|a|, B=|b|$ for the unprimed Bloch lengths, and $r=pq$. Put $c=C(\rho)>d=C(\rho')$. The following facts from [1, §§2–3] fix conventions. For the spin-flip roots $x\ge y\ge z\ge0$ put $t=x^2+y^2+z^2$. In the notation of the question,
$$
 W=-\det(T-ab^t)=2\operatorname{tr}[(\rho J\bar\rho J)^2]-t^2,
 \qquad 4t=1-A^2-B^2+\|T\|_F^2.
$$
Here the zero determinant of $\rho$ is essential. The factorization of $W$ in [1, (3)] shows $W>0$ exactly for positive concurrence. Primed data have $a'=pa,b'=qb,T'=rT$, hence $W'=r^3W>0$ and $d>0$. The two ratios must straddle one. Otherwise one state arises from the other by two local depolarizations with parameters at most one, at least one strict. The first strict one adds a positive definite product term since both marginals of an entangled state have full rank. This contradicts the rank cap. We can therefore order the particles as above.

For a positive concurrence, the factorization also gives
$$
 \begin{aligned}
 W&=c^2(2t-c^2)+8cxyz,\qquad c=x-y-z,\\
 W&\le c(2\sqrt t-c)t,\qquad W\le c(1+c)^2/4,\\
 c^2&\le t\le (1+c^2)/2,\qquad A^2,B^2\le 1-c^2 . \tag{2}
 \end{aligned}
$$
For example, $L=x+y+z\le1$ by the trace norm bound on $\sqrt{\rho}\sqrt{J\bar\rho J}$. The product $W=cL(c+2y)(c+2z)$ is at most $cLx^2$, and $2t=L^2+c^2-4yz$. The marginal bounds follow from the convex roof [3] and concavity of the pure-state marginal formula. All formulas apply also to the primed state with $t'=v$.

The case $r\ge1$ gives $c-d<13/40$ by [1, §3, “When the tensor does not shrink”]. Equivalently use $4c^4\le d(1+d)^2$ and their scalar sign test. Hence assume $1/2<r<1$ and write $\delta=1-r$. The comparison is
$$
 4\rho'=4r\rho+\delta I+(p-r)a\cdot\sigma\otimes I
                   +(q-r)I\otimes b\cdot\sigma. \tag{3}
$$

## 3. Two uses of a null ray

Choose any unit vector $\psi\in\ker\rho'$. Let $k=|\psi^tJ\psi|$, $u=\sqrt{1-k^2}$. If $u=0$ both one-site expectations vanish and (3) has strictly positive expectation, a contradiction. Put the vector in Schmidt form $\cos\theta|00\rangle+\sin\theta|11\rangle$, with $\cos(2\theta)=u$, $\sin(2\theta)=k$, by local changes of basis. Write $a_z=\xi$, $b_z=-\eta$ in these bases.

**Compression lemma.** With $s_q=\sqrt{1-q^{-2}}$ one has
$$
 B\ \ge\ \frac{\delta(1+k s_q)}{(q-p)u}. \tag{4}
$$

Indeed the even principal block of $\rho'$ is $H$ times the projector on the orthogonal even vector. Its diagonal difference is $-uH=(p\xi-q\eta)/2$. Write $D=q\eta-p\xi=2uH$ and $Z=(q-p)\eta$. The even block of $\rho$ has trace $(H-\delta/2)/r$, diagonal difference $(\xi-\eta)/2$ and off-diagonal magnitude $kH/(2r)$. Positivity implies
$$
 2H-\delta\ge\sqrt{r^2(\xi-\eta)^2+4k^2H^2}.
$$
In particular $D\ge u\delta/(1-k)=(1+k)\delta/u$. Squaring and using $r(\xi-\eta)=q(Z-D)$ gives
$$
 q^2(Z-D)^2\le(D-\delta/u)^2-(k\delta/u)^2 .
$$
For $l\ge h\ge0$, $l-q^{-1}\sqrt{l^2-h^2}\ge h s_q$ by Cauchy–Schwarz. Apply this with $l=D-\delta/u$ and $h=k\delta/u$. It gives $(q-p)B\ge Z\ge\delta/u+h s_q$, as required.

**Product lemma.** Write $P=\operatorname{tr}((\rho')^2)$ and $e_3$ for the third elementary symmetric polynomial of the eigenvalues of $\rho'$. Then
$$
 x'y'z'=k e_3,\qquad e_3\le E(P),\quad
 E(P)=\frac{(1+2h)(1-h)^2}{27},\quad h=\sqrt{(3P-1)/2} . \tag{5}
$$
For rank below three both products vanish. At rank three let $U$ contain the three orthonormal eigenvectors and $\Lambda$ the positive eigenvalues on the diagonal. The spin-flip roots are the singular values of $\sqrt{\Lambda}\,U^t J U\sqrt{\Lambda}$ by cycling factors. In the unitary matrix $[U,\psi]^tJ[U,\psi]$, the leading three-row principal minor has magnitude equal to the magnitude of the complementary diagonal entry by the inverse formula. This proves the identity. At fixed sum one and square sum $P$, the maximal product of three nonnegative numbers occurs at two equal smaller entries. A boundary zero gives zero. At an interior extremum with unequal entries the multiplier equations for the log product make each entry solve the same quadratic. The two possibilities have products $(1-3h^2\pm2h^3)/27$ whenever feasible. This proves the bound including the uniform case. Extend $E$ to the left of $1/3$ by its tangent $1/27+(1/3-P)/6$ and to the right of 1 by zero. This extension is convex and nonincreasing since the interior derivative is $(h-1)/6$.

## 4. Taking the most adverse power ratio

Let $p\ge p_0$, where $p_0$ is $1/2$ or $27/50$. Set $Q=p_0^2$, $q_0=r/p_0$. Define
$$
 M=\left[\frac{r(1-r)}{r-Q}
       \frac{1+k\sqrt{1-Q/r^2}}{\sqrt{1-k^2}}\right]^2.
$$
We claim
$$
 (q^2\pm r^2)B^2\ge (1\pm Q)M,\qquad
 QM\le r^2(1-c^2). \tag{6}
$$
To prove this, substitute the lower bound (4) for $B$ and increase $q$ continuously to $q_0$ holding $r,k$ fixed and $p=r/q$. Feasibility of the necessary bound $\delta(1+k s_q)\le q-p$ persists, since $(q-p-\delta)/s_q=(q-1)(1+p)/s_q=(q+r)\sqrt{(q-1)/(q+1)}$ increases. It gives
$$
 \frac{k}{s_q(1+k s_q)}
 \le\frac{q^2(1+p)}{(q+1)(q-p)}.
$$
The logarithmic derivative of $\sqrt{q^2-r^2}(1+k s_q)/(q-p)$, multiplied by $q^3$, equals
$$
 \frac{k}{s_q(1+k s_q)}
   -q^2\left(\frac{2p}{q-p}-\frac{p^2}{1-p^2}\right).
$$
This is nonpositive. Indeed $2p-p^2(q-p)/(1-p^2)-(1+p)/(q+1)$ is concave in $q$ at each fixed $p$, nonnegative at $q=1$ for $p\ge1/2$ and zero at $q=1/p$. For the plus sign the logarithmic derivative is smaller. This proves the two first inequalities at $q_0$. Adding gives $q^2B^2\ge M$, which with $q\le q_0$ proves the last.

Put $w=A^2$. Substitution into the two purity identities yields
$$
\begin{aligned}
 v&=r^2t+\tfrac14[1-r^2+(r^2-p^2)w-(q^2-r^2)B^2]
       \le V(t,w)=r^2t+\tfrac14[1-r^2+(r^2-Q)w-(1-Q)M],\\
 P&=v+(p^2 w+q^2 B^2)/2
       \ge P_0(w)=r^2c^2+\tfrac14[1-r^2+(r^2+Q)w+(1+Q)M].
\end{aligned} \tag{7}
$$
The second line uses the exact expression for $v$ before applying (6).

## 5. Two simultaneous necessary tests

Suppose $c-d\ge g$. Use $g=345/1000$ for the full domain and $333/1000$ when $p_0=27/50$. Set $d_0=c-g$, $V_*=\max(V,d_0^2)$, $Y(t)=r^3 c^2(2t-c^2)$, $t_0=c^2$, $t_1=(1+c^2)/2$. Equations (2), (5) and (7) require
$$
\begin{aligned}
 4Y(t_0)&\le d_0(1+d_0)^2,\\
 0&\le F(w)=d_0^2(2V_*(t_0,w)-d_0^2)+8d_0 k E(P_0(w))-Y(t_0),\\
 0&\le H(w)=\max_{i=0,1}\{d_0(2\sqrt{V_*(t_i,w)}-d_0)V_*(t_i,w)-Y(t_i)\}.
\end{aligned} \tag{8}
$$
To see this, first increase $v$ to $V_*$ and then $d$ to $d_0$. The two upper expressions in (2) involving $t$ and the exact formula with $xyz$ are nondecreasing under these changes in the range used. For $F$ the increase in the first term per unit increase of $t$ is at most $2d_0^2 r^2$, smaller than $2r^3 c^2$ since $d_0/c\le1-g<1/\sqrt2$. Thus its most permissive test uses $t_0$. For $H$ the function of $V$ is convex and nondecreasing after imposing the floor. Its excess over $Y(t)$ is convex in $t$, so the endpoints suffice. This step extends the endpoint method of [1, §6].

Finally $F$ and $H$ are convex in $w$. Interpolate both by their upper chords between $0$ and $1-c^2$. There must be a **common** chord parameter in $[0,1]$ at which both are nonnegative. This includes $c=1$, when the chords are constant. The exact computation below excludes that possibility.
## 6. Integer verification

Run [check.py](check.py) and [stress.py](stress.py) with Python 3.9 or later. Each covers the complete closed box $g\le c\le1$, $p_0\le r\le1$, $0\le k\le1$. The physical argument uses $r<1$, $k<1$, and the boxes touching these endpoints only need lower bounds on $M$. All interval endpoints are integer multiples of $10^{-10}$. No decision uses floating-point arithmetic. [Test instructions](tests.md) give counts and replay details.

Here are the rounding rules, in real units. The letters $c,C,r,R,k,K$ in a box denote its three pairs of endpoints. Upper products use ceiling division, lower products floor division. The integer square root rounds down and adding one unit gives an upper enclosure.

* First exclude by the first inequality of (8), using the lower endpoint on the left and the upper endpoint on the right. For (6), the factor $r(1-r)/(r-Q)$ decreases, while $\sqrt{1-Q/r^2}$ and $(1+k\sqrt{1-Q/r^2})/\sqrt{1-k^2}$ increase in their respective variables. Thus the first factor at $R$ and the rest at $r,k$ give a lower bound. The integer named b represents a lower bound on $M/4$ in check.py and on $M$ in stress.py. This accounts for the different multipliers 3 and 5 in the first script. The second exclusion uses $QM>R^2(1-c^2)$ with outward rounding.
* At both chord endpoints use upper bounds in $V$, lower bounds in $P_0,Y$, and the upper endpoint of $d_0$. For the right chord endpoint $w$ ranges from $1-C^2$ to $1-c^2$. The routine E rounds the inner root down since the polynomial is decreasing on $0\le h\le1$. The floor $V_*\ge d_0^2$ ensures the required monotonicity in the cubic test.
* For speed the first script groups the first two terms of $F$ involving $V_*$ and $Y$ as
$$
  2d_0^2(V_*-j)-(j-d_0^2)^2,\qquad j=r^{3/2}c^2 .
$$
Here $V_*-j$ is the larger of $d_0^2-j$ and the bracket of (7) divided by four minus $(r^{3/2}-r^2)c^2$. The minimum of $r^{3/2}-r^2$ on an interval is at an endpoint. The code subtracts only a lower bound on $(j-d_0^2)_+^2$ and multiplies a negative upper bound on $V_*-j$ by the lower bound on $d_0^2$. The second script uses the ungrouped form of (8).
* If the resulting upper chord pairs are $(f,h),(F,j)$, discard when either coordinate is strictly negative at both ends. When each end fails on a different coordinate, the two affine inequalities intersect exactly when the product of nonnegative endpoint values is at least the product of the two negative values. Equality and all undecided cases trigger subdivision. The two children share the splitting endpoint and exhaust the parent. An unsplittable unresolved box raises an exception.

The two traversals terminate with all boxes excluded, giving the stated strict bounds.

## 7. Limitation

Take $g=1/3$, $c=0.73$, $r=0.641$, $k=0.14$, $p_0=1/2$, $w=0.75(1-c^2)$. The relaxed tests permit this point. For example at $t=c^2$ the right side of the middle test in (8) exceeds zero by about $0.00183$. This is a scalar relaxation, with no claim that such a state exists. The compression fixes only one two-row principal block. Constraints coupling that block to the other two rows, or a stronger estimate on the third product, could be decisive.
