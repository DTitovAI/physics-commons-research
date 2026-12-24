# 2. A two-scale path estimate and the order of rectangular loop defects

Use any coordinate for time. For a coordinate rectangle of integer sides $m,n\ge1$ write
$$
 w_b(m,n)=\tfrac13\mathbb E\operatorname{ReTr} U_{m\times n},
 \qquad D(m,n)=6(1-w_b(m,n)).
$$
The expectation of the trace is real by charge conjugation. $D$ is the expected squared chord distance to the identity. For the periodic limits of [section 1](1-transfer.md), all large $b$ and **all** side lengths we will show
$$
 c(m+n)/b\ \le -\log w_b(m,n)
 \le C\left((m+n)/b+mn/b^2\right). \tag{3}
$$
In particular $D(m,n)\asymp\min(1,(m+n)/b)$. Constants are independent of the limiting subsequence. The proof of the upper bound on $D$ is used in the spectral result.

## 2.1. The initial area estimate

For a straight spatial line $L_m$ of length $m$ in temporal gauge, $D(m,n)$ is the squared $L^2$ distance between the matrix products at times 0 and $n$, since the two vertical sides are identities. This uses the auxiliary space, with the same endpoints in adjacent slices, and assigns no open line to the physical vacuum sector. For any spatial slice function $f$ the squared distance after $n$ steps is at most $n$ times its one-step counterpart by $1-t^n\le n(1-t)$ in the auxiliary spectral representation. Consequently $D(m,n)\le nD(m,1)$. Interchange axes and apply the plaquette estimate to obtain
$$
 D(m,n)\le C mn/b. \tag{4}
$$
Thus interchanging two successive perpendicular straight segments of lengths $l_1,l_2$ in a path costs at most $C\sqrt{l_1 l_2/b}$ in root mean square of the matrix difference. The remaining unitaries cancel in the norm. This is valid also for negatively oriented segments. All comparisons by successive swaps below use the triangle inequality in $L^2$.

## 2.2. A family of paths with the same endpoints

Use three spatial coordinates $x,y,z$. For a power of two $s\ge1$ put $l_s=2(s-1)$. We describe $s^2$ paths from $(0,0,0)$ to $(l_s,i,j)$, $0\le i,j<s$. Start at $(0,0,0)$. At the start of stage $k=1,2,4,\ldots,s/2$ the position is
$$
 (2(k-1),\ i\bmod k,\ j\bmod k).
$$
Advance $2k$ units in $x$, numbered locally by $a=0,\ldots,2k-1$. Just before step $a=i\bmod k$ increase $y$ by $k$ if the $k$ bit of $i$ is set. Just before step $a=k+(j\bmod k)$ increase $z$ by $k$ if the $k$ bit of $j$ is set. Here the bit test is $\lfloor i/k\rfloor\bmod 2=1$, and likewise for $j$. This gives the induction and the prescribed endpoint. Empty stages are allowed.

Let $p_e$ be the fraction of labels using an unoriented edge. At stage $k$, an $x$ edge specifies the two residues modulo $k$. For a $y$ edge its layer gives the $i$ residue and its $z$ coordinate gives the $j$ residue. The argument for a $z$ edge interchanges the coordinates. Thus $\max p_e\le1/k^2$ there and $\sum p_e\le4k$ in that stage. The layers are disjoint, so
$$
                       \sum_e p_e^2\le8 . \tag{5}
$$
Each stage has at most five straight pieces of length at most $2k$. Their square-root lengths sum over all stages to at most $C\sqrt s$. By (4), sorting these pieces into a straight advance and two coordinate offsets, with every pair swapped at most once, costs at most $Cs/\sqrt b$ in root mean square. This argument sorts pieces, not individual unit steps.

For $m\ge 2l_s$, follow this path, then go straight in $x$ to $(m-l_s,i,j)$, then follow the reflected and reversed first path to $(m,0,0)$. Call the full path $P_{ij}$. We use $m>2l_s$ so no edge repeats. Its length is at most $m+4s$. For this family
$$
                       \sum_e p_e^2\le16+m/s^2,
$$
since the middle lanes are disjoint. Let $A$ be the average of $U(P_{ij})$ and $f$ the conditional noise mean of the corresponding average of $V(P_{ij})$ as in (2). For $s\le m$,
$$
 \|f-A\|_2\le Cm/b,\qquad
 \mathbb E\|f_0-f_1\|^2\le (C/b)(1+m/s^2). \tag{6}
$$
The first follows from the conditional mean $\alpha_b^{|P_{ij}|}$. For the second, the derivative in a single ambient link of the average product of $p$ matrices has norm at most $C p_e$ by contraction, bounded derivative and absence of repeated edges. Apply (1).

## 2.3. Two choices of width

First use $s$ comparable to $m$ with $s\le m/4$ for $m\ge4$ (the largest such power of two), taking $s=1$ for smaller $m$. Sort the entire path into its straight line and cancelling transverse segments. The square-root lengths of the pieces sum to at most $C\sqrt m$, including the central segment. Thus $\|A-U(L_m)\|_2\le Cm/\sqrt b$. From (6) and the auxiliary $n$-step inequality,
$$
                    D(m,n)\le C(m^2+n)/b. \tag{7}
$$
This includes the two endpoint errors and the squared mean correction $O(m^2/b^2)$ for $b\ge1$.

Now let $m\ge n$ and take $s$ comparable to $\sqrt m$, for instance the largest power of two at most $\sqrt m/4$ if $m\ge16$, otherwise one. In this use of (6) the one-step cost is still at most $C/b$. Sort only the first and last pieces of length scale $s$ as in section 2.2. At the left the sorted path advances $l_s$ then moves by $i,j$. At the right it reverses those offsets then advances $l_s$. Slide the middle lane back across at most two rectangles of long side $m-2l_s$ and short side $h=i$ or $j$, skipping zero sizes. Apply (7) with the short side as the first argument. Each slide costs at most $C\sqrt{(h^2+m)/b}\le C\sqrt{m/b}$. Both end sorts cost $O(s/\sqrt b)$. Hence
$$
                   \|A-U(L_m)\|_2^2\le C m/b .
$$
For $m\le b$ the squared correction in (6) also obeys this estimate. Compare at the two slices and use (6) at lag $n$, giving $D(m,n)\le C(m+n)/b$. For $m>b$ use $D\le12$. Exchange the two sides when necessary. Equation (7) used only (4), so no step assumes the desired bound.

## 2.4. Lower bound on the defect and extension to long loops

For the upper bound on $w_b$ select a subset of the perimeter links with no two in a common elementary plaquette. Each link has at most 18 conflict neighbors, so a greedy choice keeps at least $2(m+n)/19$ links. Condition on all the others. The chosen links are independent by finite-set resampling. Each conditional log density with respect to Haar is a sum of at most six terms $b\operatorname{ReTr}(U A)$ with unitary $A$, up to a constant, allowing adjoints by cycling and taking the real part.

Each such link satisfies $\|\mathbb E U\|_{\rm op}\le1-c/b$ under its conditional law for $b\ge1$. To see this, multiply on the left by $\exp(\pm i B/\sqrt b)$ for $B=\operatorname{diag}(1,1,-2)$. The second derivative of the log density on either curve parametrized by angle is bounded by $C b$. At each $U$ one of the two signs has nonnegative initial slope, hence the new density is at least $e^{-C}$ times the old one. For every unit vector $v$ the displacement of $Uv$ for either sign has norm at least $c/\sqrt b$ by the three nonzero eigenvalues of $B$. Compare both endpoints with the fixed conditional mean of $Uv$, integrate, and change variables separately on the two sign regions by Haar invariance. This gives $c/b\le(2+4e^C)\mathbb E\|Uv-\mathbb E Uv\|^2$. The latter variance equals $1-\|(\mathbb E U)v\|^2$. This proves the claim with a changed constant. The reverse orientation has the same contraction. Taking conditional expectations in the ordered word yields $|w_b|\le\exp(-c(m+n)/b)$.

For the other direction choose $q=\lfloor c_0 b\rfloor$ with $c_0>0$ small and $b$ sufficiently large. For $m,n\le q$ section 2.3 gives $w_b\ge1/2$ and $-\log w_b\le C(m+n)/b$. Separately in each side, $w_b$ is a moment sequence of a probability on $[0,1]$, by the normalized sum of open-line spectral measures of section 2.1. Thus $w_b(m',n)\ge w_b(m,n)^{m'/m}$ for $m'\ge m$ by Jensen, and similarly in $n$. Apply twice from $\min(m,q),\min(n,q)$. This gives positivity and the upper bound in (3) since
$$
 \frac{mn}{b}\left(\frac1{\min(m,q)}+\frac1{\min(n,q)}\right)
 \le C\left(\frac{m+n}b+\frac{mn}{b^2}\right).
$$
The conditional contraction and section 2.3 prove the asserted two-sided order for $D$.

## 2.5. Scope of the area-only question

In particular any large-side area rate defined by $-\log w_b(m,n)/(mn)$ as both sides grow has limsup at most $C/b^2$. No positive lower bound on that area rate follows. This differs from the required upper bound on loop expectations in [YM-C3](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C3/), whose boundary conditions are also different.

Consider the question following (5.2) in [Chatterjee, *Yang–Mills for probabilists*](https://arxiv.org/pdf/1803.01950). In this periodic SU(3) class there is no pure area limit $\log w_b(\lfloor R/\epsilon\rfloor,\lfloor S/\epsilon\rfloor)\to-dRS$ for all $R,S>0$, $0<d<\infty$, as $b\to\infty$, $\epsilon\to0$. The lower bound in (3) forces $\limsup 1/(b\epsilon)\le dRS/[c(R+S)]$ for every fixed pair, hence $1/(b\epsilon)\to0$. The upper bound then forces the logarithm to zero. For the unnormalized trace replace $-\log w_b$ on the proposed limit side by $\log 3+dRS$. Fixing $R=S=1$ first forces bounded $1/(b\epsilon)$. The upper bound then goes to zero as the fixed lengths go down to zero after the scaling limit, contradicting $\log 3$. Integer rounding makes no difference.

This excludes dropping the perimeter term altogether in this setting. Neither the existence of the renormalized limit nor the need for a specifically **diverging** rather than finite perimeter coefficient is proved. The result is restricted to the direct periodic class.

[Transverse interpolation and the local change of variables](3-frame.md)
