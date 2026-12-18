# Two-sided charges for hard-core occupancy

## 1. Results

Write $G$ for a finite simple graph, $N(v)$ for an open neighborhood, $d_v=|N(v)|$, $\Delta=\max d_v$ (zero for the empty graph). Draw an independent set $I$ with probability $\lambda^{|I|}/Z$ at common $\lambda>0$. Set
\[
 w_v=\frac{\lambda}{1+(1+d_v)\lambda},\qquad
 D_G=\mathbb E|I|-\sum_v w_v.
\]
The [question PC-15172](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15172) is Conjecture A of Davies and Kang [1]. See [review.md](review.md) for the comparison.

**Theorem.** The following are sufficient conditions, separately, for $D_G\ge0$.

* $\lambda\Delta\le 6$ on arbitrary graphs.
* On every induced path $x,v,z$ with center $v$, one has $w_x+w_z\ge w_v$.

In the first case equality holds precisely for disjoint unions of cliques. For an activity-independent version of the second condition it suffices to require
\[
 (d_x-d_v)_+(d_z-d_v)_+\le(1+d_v)^2                      \tag{1}
\]
on every such path. Under (1) equality at any finite positive activity again characterizes unions of cliques. For instance the conclusion holds at all activities if $\Delta\le 2\min_v d_v+1$ on each nonempty component, with degrees and maximum taken in that component. The condition is local and permits much larger global degree dispersion. A finite rational verification for the first assertion is included. The general conjecture beyond these regimes remains open here.

## 2. A configuration identity

Put $k_v=|I\cap N(v)|$ and $p_v=\Pr(v\in I)$. For $x\sim v$, let $q_{xv}=\Pr(x\in I,k_v=1)$. Swapping $x$ and $v$ shows $q_{xv}=q_{vx}$. Insertion when $k_v=0$ gives $\Pr(k_v=0)=(1+1/\lambda)p_v$. Thus
\[
 1=(1+1/\lambda)p_v+\sum_{x\sim v}q_{xv}+\Pr(k_v\ge2).
\]
Multiply by $w_v$, sum and use symmetry of $q$. This proves
\[
 D_G=\mathbb E\sum_{v:k_v\ge2}
        \left(\sum_{x\in I\cap N(v)}w_x-w_v\right)
     =\sum_x\sum_{v\sim x} T_{xv},                         \tag{2}
\]
where $T_{xv}$ is the expectation of $w_x-w_v/k_v$ on the event $x\in I,k_v\ge2$, with zero contribution outside that event. The first expression proves the induced-path test. With $a=1+1/\lambda$ the two-endpoint inequality simplifies to $(d_x-d_v)(d_z-d_v)\le(a+d_v)^2$ when both endpoints have larger degree, and holds automatically otherwise. This proves (1) and strictness on any induced path at finite activity, since just its two endpoints can occur. Graphs with no induced three-vertex path are exactly unions of cliques.

The second expression in (2) allows compensation across configurations. For example on $K_{2,7}$ at $\lambda=6/7$ a degree-two center with both its neighbors occupied has negative contribution in the first expression. Testing configurations separately cannot establish the first assertion of the theorem.

## 3. Charging one oriented edge

For the rest of the proof assume $\lambda\Delta\le6$. At each $x$ set $A=\lambda d_x$ and
\[
 L_x=\{v\sim x: w_v>2 w_x\}.
\]
If $v\notin L_x$ is adjacent then $T_{xv}\ge0$, since $w_v/w_x\le 2$. For each $v\in L_x$ we will prove
\[
 T_{xv}+\tfrac45 T_{vx}
 +\frac{1}{|L_x|}\sum_{y\in Y\setminus L_x} s_{xy}T_{xy}>0,       \tag{3}
\]
where
\[
 Y=N(x)\setminus(N(v)\cup\{v\}),\qquad
 s_{xy}=\begin{cases}1/5&x\in L_y,\\1&x\notin L_y.\end{cases}
\]
Each possibly negative orientation is used only as a first term. Each nonnegative orientation used in a reverse term spends $4/5$ of its value and retains $1/5$. Otherwise its entire value is available. The final sums use that available amount at most $|L_x|$ times divided by $|L_x|$. Thus no unit of credit is used twice.

Fix such $x,v$. Define
\[
 B=\lambda d_v,\quad H=\frac{1+A}{1+B}>2,\quad h=\frac{w_v}{w_x}
 =\frac{1+\lambda+A}{1+\lambda+B}\in(2,H),\quad
 b=\lambda|N(v)\setminus(N(x)\cup\{x\})|.
\]
Then $Y$ has scaled size $\lambda |Y|=A-B+b>0$. Write $q=q_{xv}>0$, and call a neighbor $y$ of an occupied $x$ private if $k_y=1$. In the event defining $q$, the remaining configuration outside the two closed neighborhoods is exactly the hard-core measure on the induced remainder $R$. In particular $q=\lambda Z_R/Z$.

**Loss.** For $x\in I$ and $k_v=i+1$, the $i$ extra occupied neighbors of $v$ are from a set of size $b/\lambda$. Delete them to obtain a configuration counted by $q$. Consequently this event has probability at most $q b^i/i!$. Dropping positive contributions gives
\[
 T_{xv}/(q w_x)\ge -F(b,h),\qquad
 F(b,h)=\sum_{i=1}^{5}\frac{b^i}{i!}\left(\frac{h}{i+1}-1\right)_+ .       \tag{4}
\]
The truncation is exact for the loss bound since $h\le7$.

**Reverse gain.** For $y\in Y$ let $r_y$ be the probability it is private given the event defining $q$. Put $D=\lambda d_y$. Then
\[
 r_y=Z_{R-N(y)}/Z_R\ge(1+\lambda)^{-d_y}\ge e^{-D},         \tag{5}
\]
by deleting the indicated vertices and bounding the total weight of their possible subsets. From any configuration counted by $q$ with $y$ private, remove $x$ and insert $v,y$. The resulting $x$ has exactly two occupied neighbors. For fixed $x,v$ this map is injective even as $y$ varies, since the other neighbor is recoverable. Weight increases by the factor $\lambda$. The other contributions to $T_{vx}$ are nonnegative. Hence
\[
 \tfrac45 T_{vx}/(q w_x)\ge \lambda m(h)\sum_{y\in Y}r_y,
 \qquad m(h)=\tfrac45(h-\tfrac12).                         \tag{6}
\]

**Failed insertions.** For $y\in Y\setminus L_x$ the configurations counted by $q$ with $y$ nonprivate already give
\[
 T_{xy}/(q w_x)\ge (1-r_y) P_y,\qquad P_y=(1-w_y/(2w_x))_+.   \tag{7}
\]
For $y\in L_x$ put the available credit equal to zero, which agrees with $P_y=0$. For every $y$ we have
\[
 P_y\ge\min\left\{\tfrac12,\left(1-\frac{1+A}{2(1+D)}\right)_+\right\}. \tag{8}
\]
When $D\le A$ the ratio $(1+A)/(1+D)$ bounds $w_y/w_x$ above. When $D>A$ use $w_y/w_x\le1$ instead. If $s_{xy}=1/5$, the actual weight ratio gives $P_y>3/4$.

The function $F(b,h)$ is convex in $h$. The lower bounds on credits in (6)–(7) are affine in this argument, keeping the actual $r_y,P_y,L_x,s_{xy}$ fixed. It suffices to beat (4) at $h=2$ and $h=H$. At 2 the loss vanishes and (6) is strictly positive. Below use $H$ and write $m=m(H)$.

## 4. Reduction to two scalars

Write $\ell=|L_x|/d_x>0$, $\delta=(B-b)/A$. Thus $|Y|/d_x=1-\delta$, and
$0\le\delta\le B/A\le5/12$, since $B<(A-1)/2$ and $A\le6$. Combining (6) and (7), the normalized credits are bounded below by
\[
 \frac1{d_x}\sum_{y\in Y}\left[A m r_y+
             \frac{s_{xy}P_y}{\ell}(1-r_y)\right].           \tag{9}
\]

**Small center, $1<A\le5/2$.** Each bracket is at least $3/20$. For $D\le2$ use $A m r_y\ge(6/5)e^{-2}>3/20$. For $D>2$ either $s_{xy}=1$ and (8) gives $P_y\ge 5/12$, or $s_{xy}P_y>3/20$. Use $Am\ge6/5$ in the convex combination. Meanwhile
\[
 F(b,H)\le(1-\delta)F(B,H),\qquad
 F(B,H)\le 9/64+1/432<3/20.
\]
The first inequality follows from $b\le(1-\delta)B$. Only the first two terms can contribute. The first is bounded by $B(3/4-B)_+\le9/64$, and the second by $B^2(1/6-B)_+/2\le1/432$. This proves (3) here.

**Large center, $5/2\le A\le6$.** Now $s_{xy}=1$, since $D\le6\le 2A+1$. Put
\[
 B_* = 7/H-1,\qquad F_*=F(B_*,H),\qquad U=6m,\qquad a=U e^{-5/2}.
\]
At fixed $H$, $B/A=1/H-(1-1/H)/A$ increases with $A$. Hence $F(B,H)/A\le F_*/6$ term by term. Since $b/B=1-\delta A/B\le 1-12\delta/5$,
\[
 (6/A)F(b,H)\le (1-12\delta/5)F_* .                         \tag{10}
\]
Scale (9) by the same $6/A$. For $D\le5/2$ each scaled bracket is at least $a$ by (5), including in particular every member of $L_x$. For $D\in[5/2,6]$, (8) gives $P_y\ge 1-7/(2(1+D))$, since the latter is at most $1/2$. Minimize the affine expression in $r_y$ over $[e^{-D},1]$, and use $6/A\ge1$. The bracket after scaling is at least
\[
 \min\{a,V+W/\ell\},\qquad V=U e^{-D},\quad
 W=(11/12)\left(1-\frac7{2(1+D)}\right),                    \tag{11}
\]
because $1-e^{-5/2}>11/12$.

Let $g$ be the minimum of (11) over $D\in[5/2,6]$. At least $(\ell-\delta)_+ d_x$ of the neighbors in $Y$ belong to $L_x$. Therefore the scaled total credit is at least
\[
 (\ell-\delta)_+ a+(1-\delta-(\ell-\delta)_+)g.              \tag{12}
\]
To dominate (10) strictly, it suffices to prove, for $2\le H\le7$, $5/2\le D\le6$, $0<\ell\le1$,
\[
 a>F_*,\qquad V+\tfrac{12}{5}W>F_*,\qquad
 \ell a+(1-\ell)(V+W/\ell)>F_* .                           \tag{13}
\]
Indeed both sides of the comparison are piecewise affine in $\delta$ on $[0,5/12]$. At zero use the first and third conditions. At $5/12$ the loss bound is zero. At an interior break $\delta=\ell$, use $g>F_*$ there by the first two conditions and $1/\ell\ge12/5$. Then $(1-\ell)g>(1-12\ell/5)F_*$. This proves the comparison.

## 5. Reproducible rational certificate of (13)

The function `certify` in [check.py](check.py) is the finite part of the proof. Here are the complete bounds it tests. All endpoints are included.

1. Split $H$ at $2+i/50$ for $0\le i\le250$ and $D$ at $5/2+j/30$ for $0\le j\le105$. For a cell with endpoints $h_-,h_+,d_-,d_+$, bound $F_*$ above by $f=F(7/h_- -1,h_+)$ by separate monotonicity. Use $u=(24/5)(h_--1/2)$ as a lower bound on $U$.
2. Write $E(z)=10^{-8}\lfloor 10^8\sum_{i=0}^{29}(-z)^i/i!\rfloor$. The Taylor remainder has positive sign. Use lower bounds $a_0=u E(5/2)$, $v=u E(d_+)$, $w=(11/12)(1-7/(2(1+d_-)))$ on $a,V,W$. The auxiliary check $e^{5/2}>12$ uses the degree-eight partial sum.
3. Check $a_0>f$, $v+12w/5>f$ and positivity on $0<\ell\le1$ of
\[
 (a_0-v)\ell^2+(v-w-f)\ell+w .
\]
The leading coefficient is positive. For an interior minimum use the negative discriminant test. The right endpoint is handled by $a_0>f$. For a minimum at zero, use $w\ge0$ and the strictly positive quadratic term on the open side.

All 26,250 cells pass. This ends the proof of (3). If any $L_x$ is nonempty, (3) and the budget accounting give strictness. Otherwise every term in the first expression of (2) is nonnegative. Even if both endpoint weights are exactly half the center weight on some path, the first assertion still needs a strict witness. Choose a noncomplete connected component and a vertex of **maximum degree** in that component. Its neighborhood cannot be a clique, since otherwise all its neighbors would already have full degree inside that clique and there would be no outside vertex. At this center each endpoint weight is at least the center weight, so the two-endpoint configuration is strictly positive. This completes the equality statement.

The graph enumeration after `certify` is a test of the counting identities and examples. It plays no role in extending the proof to arbitrary orders.


## 6. A failed simplification and a weighted corollary

**Why amortize over several edges?** Give $x$ a neighbor $v$ and 29 other neighbors, each with 29 private leaf children. Attach a four-clique to $v$ by joining $v$ to all four vertices, and add no other edges. Take $\lambda=1/5$. Then $\Delta=30$, $h=w_v/w_x=(1+31\lambda)/(1+6\lambda)$. In units $q_{xv}w_x$, the loss on $x\to v$ is exactly $4\lambda(h/2-1)>1/2$, since precisely one of the four clique members can be added when $x$ is occupied. In the reverse direction each other neighbor of $x$ competes with its own 29 leaves. Even ignoring the subtracted cost, the reverse gain is at most
\[
 h\big[(1+\lambda/(1+\lambda)^{29})^{29}-1\big]<1/10.
\]
These strict comparisons are checked rationally. Thus the sum of just the two orientations is negative inside the proved range. Failed insertions in (7) are essential to this proof.

**A different multivariate statement.** Give the original vertices arbitrary activities $z_x\ge0$, and put $s_x=\sum_{v\in N[x]}z_v$, using the closed neighborhood. Then
\[
 \mathbb E_{\mathbf z}|I|\ge\sum_x\frac{z_x}{1+s_x}
 \quad\text{if}\quad \max_x s_x\le6.                      \tag{14}
\]
For rational activities write $z_x=n_x\lambda$ with integer $n_x\ge0$ and common $\lambda>0$. Replace each vertex by a clique of size $n_x$ and each original edge by all cross edges. At most one member per clique can be occupied. Summing over which one gives exactly the desired law on the original vertices. Each copy of $x$ has degree $s_x/\lambda-1$. Thus the theorem applies and its right side groups to (14). Approximate real activities from below and use continuity of finite sums with positive partition function. The induced-path criterion transfers in the same manner for rational activities with copy weights proportional to $1/(1+s_x)$. For arbitrary real activities the latter also follows using strict inequalities and then an overall scaling up to their endpoint. Indeed scaling down makes every saturated comparison strict after clearing denominators, as in (1), so rational approximation is allowed. This denominator uses the neighbors' actual activities and differs from $1+(d_x+1)z_x$.
