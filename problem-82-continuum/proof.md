# A continuum of two-qubit measurements with sharp efficiency threshold two thirds

Denis Titov · Independent researcher

## 1. Result

For a pure two-qubit state choose Schmidt bases in which it is
$(|00\rangle+q|11\rangle)/\sqrt{1+q^2}$, $0\le q\le1$. After any necessary local swaps, take the plus eigenvectors on the two arms proportional to $(z,1)$ and $(w,1)$, respectively, with $z,w\in\mathbb C$. The unoriented Bloch axes then have inclinations $2\arctan |z|$ and $2\arctan |w|$ to their respective Schmidt axes. For a maximally entangled state fix a compatible choice of bases. Each detector independently erases the intended binary result with probability $1-\eta$.

**Theorem.** For every such state there is one local model at $\eta=2/3$ for the entire pair of closed disks
$$
 |z|, |w|\le d=1/20.
$$
It reproduces all nine probabilities for every pair of inputs. Thus the number of settings may be arbitrary. Over states and menus in the disks the infimum efficiency for violation is exactly $2/3$, also for every smaller positive radius.

Further independent erasure gives every $\eta\le 2/3$, including the requested $33/50$. Binary POVMs with eigenaxes in the disks follow by local stochastic relabeling on clicks using the eigenvalues of the effects. Effects proportional to the identity pose no restriction. Convex mixtures work when the same measurements meet the hypotheses for each component in its own Schmidt bases. We claim no such decomposition for a general mixed state.

This strengthens [submission 1031](https://github.com/OpenRSI-Foundation/physics-commons/issues/1031) from $1/(9n)$ for at most $n\ge8$ settings per side at $2/3$, and from $3/100$ for eight at $33/50$. Both the radius and the absence of a count restriction matter. The unrestricted search in [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) remains open. The radius is sufficient and no optimal radius is claimed.

## 2. Local blocks and targets

A block of length $b$ is a hidden-variable measure of mass $b$. It may carry additional shared random variables, then independent local coins with probabilities depending on the local input and the shared variables. All choices are measurable. One uniform random variable per local coin suffices simultaneously for all settings, using comparison with the response probability. The block distribution never depends on the settings chosen. Write $0$ for erasure and $+,-$ for clicks. A charge is the integrated mass of a specified output. Write $x_+=\max(x,0)$.

The case $q=0$ is a product distribution. Otherwise put $\eta=2/3$ and
$$
 h_i=(1+|z_i|^2)^{-1},\qquad t_i=|z_i|/q,\qquad M_i=h_i(1+t_i^2),\qquad
 G_{ij}=h_i h_j |1+z_i w_j/q|^2.
$$
Use the analogous definitions on Bob's side. Direct projection gives the targets in units $c=\eta^2 q^2/(1+q^2)$
$$
 P_i(+)/c=\tfrac32 M_i,\quad
 (P_{ij}(++),P_{ij}(+-),P_{ij}(+0))/c
   =(G_{ij},M_i-G_{ij},M_i/2). \tag{1}
$$
The transposed conditions hold for Bob.

Two elementary identities will be useful.

* For $s,t\in[-d,d]$,
$$
 (s-t)^2=2\!\int_{-d\le r<l\le d}
 (\mathbf1_{s\le r}\mathbf1_{t\ge l}+
  \mathbf1_{s\ge l}\mathbf1_{t\le r})\,dr\,dl. \tag{2}
$$
The integration area is half the squared distance. These two product blocks have total length $8d^2$ and charge $(d-s)^2+(d+s)^2$ on the first arm. For two real coordinates the total length is $16d^2$ and charge $2|s|^2+4d^2$ for the vector $s$.
* For unit vectors $u,v$ in the plane and $n$ uniform on the unit circle,
$$
 \mathbb E(u\cdot n)_+=1/\pi,\qquad
 \mathbb E[(u\cdot n)_+\,\mathbf1_{v\cdot n>0}]=(1+u\cdot v)/(2\pi). \tag{3}
$$
The first identity follows by integrating the cosine. For the second use $2x_+=|x|+x$ and integrate $n$ on a semicircle. In particular $\mathbb E[(u\cdot n)_+\operatorname{sgn}(v\cdot n)]=u\cdot v/\pi$. At a zero vector choose its direction arbitrarily whenever the term is multiplied by its length.

## 3. The range $q\ge 1/5$

Temporarily use units $\eta^2/(1+q^2)$. The double clicks, with the common factor $h_i h_j$ omitted, have numerators
$$
 ++:\ |q+zw|^2,\quad --:\ |1+qzw|^2,\quad
 +-:\ |z-q\bar w|^2,\quad -+:\ |w-q\bar z|^2.
$$
Each nonnegative product below is implemented in its own block. The local response is the indicated click with probability equal to its factor divided by that factor's maximum bound, times the local $h$. Otherwise erase. The length is the coefficient times the product of the bounds. Thus in a single charge the opposite factor is replaced by its bound.

Use (2) directly for each mismatch. For a same-sign entry use the vectors $x=(\Re z,\Im z)$ and $y=(\Re w,-\Im w)$. Put $(a,b)=(q,1)$ for $++$ and $(1,q)$ for $--$. Expand
$$
 |a+bzw|^2=a^2-4qd^2+
 qd^2\sum_{\nu=1}^2\sum_{\epsilon=\pm1}
 (1+\epsilon x_\nu/d)(1+\epsilon y_\nu/d)+b^2 |z|^2|w|^2 .
$$
The constant is nonnegative. Use bounds $2$ on the linear factors and $d^2$ on each square. The length is $a^2+12qd^2+b^2 d^4$. The same-sign single charge at $z$ is $h_i(a^2+4qd^2+b^2 |z|^2 d^2)$. The mismatch costs at most $6h_i d^2$ by (2). Both charges together fit the respective single budget, since
$$
 4qd^2+d^4+6d^2\le q^2/2\le a^2/2.
$$
For the first inequality divide by $q^2$ and substitute $q=1/5$ on the left. The budgets are $\tfrac32 h_i(q^2+|z|^2)$ and $\tfrac32 h_i(1+q^2|z|^2)$. Bob has the same bounds.

In actual probabilities the length is at most $\eta^2(1+56d^2+d^4)$. Each input already clicks on mass at least $\eta^2$ by summing double clicks. On one extra block of mass $\eta(1-\eta)$ for each arm fill both remaining single charges of that arm, erasing otherwise and always erasing on the opposite arm. This fits since $56d^2+d^4<1/4$. Erase jointly on unused probability. Double clicks and singles fix the whole table.
## 4. The small-ratio range and a factorization of the deficit

Assume $0<q<1/5$ from now on. Work in units $c$ of (1). Set
$$
 T=d/q,\quad K=9/5,\quad \ell=0.805 .
$$
An input is inner if $t_i\le K$ and outer otherwise. We first construct a submeasure for (1) using the same shared blocks for all inputs. We count their full lengths even when some hidden variables give no plus anywhere.

For an inner row write $a=z_i/q=A u$, $A=t_i$, in real planar coordinates. On the opposite arm use $y=\bar w_j$ in these coordinates for **any** column. Set
$$
 v=\min(A,d)u,\quad e=(A-d)_+,\quad
 U_i=h_i(1+A^2-e^2/(1+d^2)),\quad D_{ij}=U_i-G_{ij}.
$$
Then $U_i\le M_i$, and
$$
 \frac{D_{ij}}{h_i h_j}=|v-y|^2+2e(d-u\cdot y)
              +e^2\frac{d^2-|y|^2}{1+d^2}. \tag{4}
$$
Indeed $(M_i-G_{ij})/(h_i h_j)=|a-y|^2$, and subtracting $e^2(1+|y|^2)/(1+d^2)$ gives (4). In particular this is nonnegative even in the region where an ideal mismatch can vanish.

Use a measure of length $H$ and response probabilities $\alpha_i,\beta_j$ with $\int\alpha_i\beta_j=D_{ij}$. Multiply every row response below by $h_i$ and every column response by $h_j$.

1. Use the two-coordinate threshold blocks (2) with $v,y$, of length $16d^2$.
2. On length $4\pi d(K-d)$ use a uniform circle direction $n$. The row probability before multiplying by $h_i$ is $e(u\cdot n)_+/(K-d)$. The column probability before multiplying by $h_j$ is $(1-(|y|/d)\operatorname{sgn}(y\cdot n))/2$. Equation (3) gives the middle term of (4).
3. On length $(K-d)^2d^2/(1+d^2)$ use $e^2/(K-d)^2$ and $1-|y|^2/d^2$.

The transpose uses exactly the same rule with $w$ and $z$ exchanged. Define $S_i=\int\alpha_i$, $J_j=\int\beta_j$. We will use
$$
 H\le1.148,\quad J_j\ge\frac{2\pi d(K-d)}{1+d^2}\ge0.541,
 \qquad \ell\le U_i-S_i\le1. \tag{5}
$$
The first two follow from the lengths and the circle column alone, using $3.1<\pi<22/7$. For the last one,
$$
 S_i/h_i=2|v|^2+4d^2+4ed+e^2d^2/(1+d^2),\qquad
 (U_i-S_i)/h_i=1-(A^2-e^2)-4d^2 .
$$
Use $0\le A^2-e^2\le2Kd-d^2$ and $(1-2Kd-3d^2)/(1+d^2)>\ell$.

## 5. Sharing the inner rows and columns

Build a group L. All outer columns erase throughout. The four parts below are disjoint. In part 3 the factorization is in the **reverse** orientation, so $\alpha_j$ belongs to the inner column and $\beta_i$ to the row. Use independent local coins conditional on the shared block parameter.

1. Use half the measure of (4). Inner rows output plus with probability $\alpha_i$ and otherwise erase. Inner columns output minus with probability $\beta_j$ and otherwise plus. Add length $1/2$ on which an inner row gives plus with probability $U_i-S_i$ and otherwise erases, and inner columns always give plus. Outer rows give plus throughout both portions. The inner row has plus charge $U_i/2$, of which $D_{ij}/2$ faces a minus at an inner column and $G_{ij}/2$ faces a plus. Each inner column has plus charge
$$
 P_j=(1+H-J_j)/2,\qquad
 1/2+3d(K-d)\le P_j\le (1+1.148-0.541)/2<\ell .
$$
For the lower bound, the circle contributes at least half its length to $H-J_j$.
2. On length $p=\ell-1/2-3d(K-d)=0.0425$, inner column $j$ gives plus with probability $(\ell-P_j)/p$ and otherwise erases. Inner rows erase and outer rows give plus. Each inner column now has plus charge $\ell$.
3. Use the full reversed measure of (4). Inner column $j$ gives plus with probability $\alpha_j$ and otherwise erases. An outer row gives minus with probability $\beta_i$ and otherwise plus. An inner row gives minus with probability $\beta_i/2$ and otherwise erases.
4. On length $1-\ell$ inner column $j$ gives plus with probability $(U_j-S_j-\ell)/(1-\ell)$ and otherwise erases. Inner rows erase and outer rows give plus. Equation (5) verifies these probabilities.

An inner column has plus charge $U_j$ in L. Against an inner row it faces a plus on $G_{ij}/2$, a minus on $(U_j-G_{ij})/2$, and an erasure on $U_j/2$. Against an outer row it faces a minus on $U_j-G_{ij}$ and a plus on the rest. An inner row's own plus occurs only in part 1. In particular it faces only erasure at outer columns.

Add R, the transpose of L. In the union, for **every inner input** the three charges against any other input are
$$
 G_{ij},\qquad U_i-G_{ij},\qquad U_i/2. \tag{6}
$$
To replace $U_i$ by $M_i$ in the last two charges, use a single block of length $3T^2/2$ per arm. Each inner input on this arm gives plus with probability $(M_i-U_i)/T^2$ and otherwise minus, and outer inputs give minus. Every opposite input gives minus with probability $2/3$ and otherwise erases. These blocks have no double plus.

For later use the length of L and the plus charge $l_i$ of each outer row in L satisfy
$$
 C=(1+H)/2+p+H+1-\ell\le2.46,\qquad
 l_i=C-J_i\le1.92, \tag{7}
$$
where $J_i$ uses part 3 of L. Outside of L an outer row has so far given no plus. The same facts hold for outer columns in R.
## 6. Outer pairs

Only if $T>K$ do we need the following construction. Here both inputs are outer. Except at selected plus responses **every input gives minus**, including every inner one. This leaves (6) and all completed inner charges unchanged.

Write $t=t_i$, $u=t_j$, with unit directions $a,b$ for $z_i,\bar w_j$. Factor
$$
 G_{ij}/(h_i h_j)=(1-qtu)^2+2qtu(1+a\cdot b). \tag{8}
$$
For the second term take a block of length $4\pi q T^2$ with the circle law and probabilities $h_i(t/T)(a\cdot n)_+$ and $h_j(u/T)\mathbf1_{b\cdot n>0}$. This is exact by (3). Each input spends at most $2\pi d t_i$ for its own plus, on either arm.

For the first term put $t$ in layer $k$ when $2^k K<t\le R_k=2^{k+1}K$, $k\ge0$. For each populated layer use a group with Alice in layer $k$ and Bob in layers $\ge k$. For Bob multiply his whole plus probability by $1/2$ in the equality case, leaving it unchanged for larger layers. Use a second group with the arms exchanged. Thus unequal layers contribute once and equal layers twice at half weight. Both inputs must satisfy their local layer test to give plus.

In a group with designated first arm in layer $k$ put $R=R_k$. Multiply all first and second probabilities by $h_i,h_j$, respectively, in addition to the layer rule. Use these three measures and response probabilities before those multipliers.

| Measure | First | Second |
|---|---|---|
| length $1$ | $(1-qtT)_+^2$ | $1$ |
| $2qR\,dv$, $0<v<T$ | $(t/R)(1-qtv)_+$ | $\mathbf1_{u\le v}$ |
| $2q^2 R^2 v\,dv$, $0<v<T$ | $(t/R)^2(1-1/(qtv))_+$ | $\mathbf1_{u\ge v}$ |

They sum in product to $(1-qtu)^2$. The first two integrate to $(1-qtu)_+^2$ by integrating its negative derivative from $u$ to $T$. The last integrates the positive derivative of $(qtv-1)_+^2$ from zero to $u$. In particular the group length is $B_k=(1+dR_k)^2$. The first arm spends at most $1+(dR_k)^2$ since its charge before the $h_i$ factor is exactly $1+(qtT-1)_+^2$. The second arm spends at most $B_k$ before the possible halving.

Consequently an outer input in layer $m$ with ratio $t$ spends a total plus charge $O_i$ in Section 6 bounded by
$$
 O_i\le 2\pi dt+\sum_{k<m} B_k+1+(dR_m)^2+B_m/2. \tag{9}
$$
The following budgets hold uniformly
$$
 l_i\le M_i/2,\qquad l_i+O_i\le M_i. \tag{10}
$$
The first follows at $t=K$ from (7). For $m=0$, $R_m\le2t$ gives
$$
 l_i+O_i\le 1.92+1.5+(2+2\pi)dt+6d^2t^2.
$$
For $m\ge1$, $\sum_{k<m}B_k\le m+2dR_m+(dR_m)^2/3$ and $m\le 4^{m-1}\le t^2/12$. Thus
$$
 l_i+O_i\le 1.92+1.5+t^2/12+(6+2\pi)dt+(22/3)d^2 t^2.
$$
Subtract each right side from $(1+t^2)/(1+d^2)$ using $22/7$ for $\pi$. These quadratics have positive leading coefficients, positive values and positive derivatives at $K$ and $2K$ respectively. The first slack at $K$ exceeds $0.015$.

## 7. Completing the outer rows and columns

Take an outer row $i$. For a given column $j$, let $b_{ij}$ be the part of its plus charge $l_i$ in L facing **either kind of click**. Make a disjoint copy of L using the same law. On Alice's side keep only the outer plus responses, using minus everywhere else. On Bob's side replace each original click by erasure and each original erasure by minus. This transformation is local. The original and copy together spend $l_i$ against clicks and $l_i$ against erasures since the copy spends $l_i-b_{ij}$ against clicks and $b_{ij}$ against erasures. No additional double plus is made. Make the corresponding copy of R with the arms exchanged.

In Section 6 the whole charge $O_i$ faced clicks. Thus it remains to spend $M_i-l_i-O_i$ against minus and $M_i/2-l_i$ against erasure. Both are nonnegative by (10). For each arm use two blocks of lengths $1+T^2$ and $(1+T^2)/2$ with the opposite arm always minus and always erased, respectively. Each outer input gives plus with probability equal to its own remaining charge divided by the block length. All other responses on that arm are minus. Since $M_i\le1+T^2$, these are valid probabilities. This proves (1) simultaneously. In particular the adjustment uses only the single charges $l_i,O_i$ and has no dependence on the opposite input.

## 8. Total mass and erasure flags

If $T\le K$, omit Sections 6 and 7. Total block length is then at most $2C+3T^2$. Multiplying by $q^2$ gives at most $4.92/25+3d^2<1/4$.

If $T>K$, let $m$ be the last layer. There are at most $4^m\le T^2/K^2$ layers and $\sum_{k=0}^m R_k^2\le(16/3)T^2$. The radial groups have total length $2\sum B_k\le (4/K^2+64d^2/3)T^2$ by $(1+x)^2\le2+2x^2$. Including both copies, the two inner residual blocks, the four outer residual blocks and the phase part, the length is at most
$$
 4C+3+(6+4/K^2+64d^2/3)T^2+4\pi qT^2 .
$$
Multiplying by $q^2$ and substituting $q<d/K$ and $qT=d$ gives less than $1/4$. Hence the submeasure has physical mass $W\le c/(4q^2)\le1/9$ in either case.

Use the erasure completion from [submission 459](https://github.com/OpenRSI-Foundation/physics-commons/issues/459). First sample from nine times this submeasure, using independent erasures of probability $1/3$ with minus otherwise on any leftover probability. For a sampled original strategy choose two independent flags, one per arm with probability $1/3$, both available as shared randomness. Only if both flags occur keep the original outputs. Otherwise never output plus. A flagged arm retains its original erasure bit. An unflagged arm erases with probability zero if originally erased and $1/2$ otherwise. All non-erased replacements give minus. Thus conditional on the original strategy each arm erases with probability $1/3$ and the erasure bits are independent, since each bit uses only its respective flag and coin. All entries involving a plus are unchanged by the inflation and joint flag event. The erasure marginals and double erasure $1/9$ determine $-0$ and $0-$, then normalization determines $--$. This proves locality for the full experiment.

## 9. Sharpness

The Clauser–Horne expression $P^{++}_{00}+P^{++}_{01}+P^{++}_{10}-P^{++}_{11}-P_0^{A,+}-P_0^{B,+}$ is nonpositive for deterministic strategies by using only the plus bits. Take slopes $(0,\sqrt q)$ on one arm and $(0,-\sqrt q)$ on the other. The value is
$$
 \frac{\eta q^2}{1+q^2}\left[\eta\left(1+\frac{2}{1+q}\right)-2\right].
$$
For every $\eta>2/3$ choose $0<q<(3\eta-2)/(2-\eta)$ sufficiently small to lie inside any prescribed positive cone, meaning $\sqrt q$ is below its radius. This is the familiar Eberhard direction. Sections 2–8 prove the converse on a fixed pair of disks even with a continuum of additional input choices. $\square$
