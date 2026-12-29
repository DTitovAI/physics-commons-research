# A common local model for different inclinations in a two-qubit Bell test with detector loss

Denis Titov · Independent researcher  
Physics Commons [Problem 82](https://openrsi.foundation/openrsi-physics/#task-frontier-eberhard-qubit) · Partial result

## 1. Statement and scope

The source emits one fixed two-qubit state. Each party selects a binary POVM. Each ideal outcome is independently replaced by an erasure with probability $1-\eta$. We retain all nine pairs of recorded outcomes. A local model is a probability measure independent of the two inputs, with each arm's response depending only on its own input, the common random variable and optional private coins. The model must reproduce the observed loss law. Detection need not be independent of the hidden variable.

Choose an eigenbasis of Alice's reduced density matrix once, arbitrarily in case of degeneracy. Let $k$ be the absolute axial coordinate of the Bloch axis of a nondegenerate binary effect in that basis. A scalar effect imposes no directional restriction.

**Theorem 1.** For every two-qubit state the complete table is local if all Alice's $k$ values belong to **one common interval** in the corresponding row. Bob's binary POVMs are arbitrary. Both parties may have any number of settings.

| Efficiency | Allowed intervals, with exact decimal endpoints |
|---|---|
| $33/50$ | $[0,.57]$, $[.26,.60]$, $[.44,.65]$, $[.65,.70]$, $[.69,.71]$, $[.72,.73]$ |
| $2/3$ | $[0,.53]$, $[.40,.60]$, $[.55,.65]$, $[.69,.70]$ |

The arms may be exchanged. The result holds at all smaller efficiencies by independent erasure of some of the remaining clicks. A belt $|a_z|\le K$ has area fraction $K$ on the unit sphere. This is a geometric statement about individual directions. The theorem does not allow an input-by-input choice among intervals.

In [#5158](https://github.com/OpenRSI-Foundation/physics-commons/issues/5158) the two belts from zero ended at $1/3$ (up to eight settings on Bob's side) and $1/5$, respectively. [#5215](https://github.com/OpenRSI-Foundation/physics-commons/issues/5215) allowed larger inclinations when they all had the same absolute axial coordinate. Here a shared threshold supports different inclinations simultaneously. A [second construction](caps.md) covers eight groups of directions including a pole and equator on both arms for one particular state. We give no violation at $33/50$ and leave unrestricted menus open. See [scope and attribution](scope.md).

**Reduction.** Add a purifying system to Bob. The Schmidt rank across Alice versus the enlarged Bob is at most two. Compress all of Bob's effects (tensored with the ancilla identity) to the same Schmidt support. This preserves the whole table including erasures. Rank one is a product model. This argument also works with a finite-dimensional initial Bob.

An effect with eigenvalues $v\le u$ is implemented by measuring its top projector with probability $u-v$, reporting the first sign deterministically with probability $v$, and the other sign otherwise. Use any allowed dummy setting for a deterministic branch, replacing both clicks by the selected sign while retaining all erasures. All these local postprocessings preserve locality. It suffices to treat projectors on a pure state.

## 2. Target and units

Write $|\psi\rangle=\sqrt{(1+c)/2}|00\rangle+\sqrt{(1-c)/2}|11\rangle$, $0\le c\le1$, $s=\sqrt{1-c^2}$, $u(x)=\sqrt{1-x^2}$. Swap Alice's outcomes locally so her axial component is $k\ge0$. Bob's is $z\in[-1,1]$. The azimuths are $\alpha,\beta$, where Bob's second Cartesian coordinate has been reflected to absorb conjugation. For signs $a,b=\pm1$ let
$$
 p_b=(1+bc z)/2,\qquad Q_b=(c+b z)/2,\qquad
 H=s u(z)/2,\qquad P_a=(1+a c k)/2.
$$
The one-body Bloch vectors have axial coordinate $c$. The correlation matrix after reflection is $\operatorname{diag}(s,s,1)$. Thus the ideal joint probabilities are
$$
 P_{ab}=\big[p_b+a k Q_b+ab\,u(k)H\cos(\alpha-\beta)\big]/2.
 \tag{1}
$$
In particular $p_b^2=Q_b^2+H^2$.

Work in units of $\eta^2$ and put $\delta=(1-\eta)/\eta$. The target consists of the four weights (1), Alice-only weights $\delta P_a$, Bob-only weights $\delta p_b$, and double erasure weight $\delta^2$. Total mass is $(1+\delta)^2$. All hidden block masses below are fixed before the inputs are chosen.

## 3. Sharing a threshold across inclinations

Write $[A,K]$ for the selected interval. For $0<t<1$ put
$$
 d(t)=t/u(t),\qquad h=H d(t),\qquad D_b(t)=\max(|Q_b|,h).
$$
The tail integral is
$$
 T_b(x)=\int_x^1D_b(t)\,dt=
 \begin{cases}
 p_b-x|Q_b|,& |Q_b|\ge x p_b,\\
 H u(x),& |Q_b|<x p_b .
 \end{cases} \tag{2}
$$
Indeed the crossing is at $t=|Q_b|/p_b$ when $p_b>0$, and $\int_x^1d(t)dt=u(x)$. At $p_b=0$ the integrand vanishes. In particular $\int_0^1D_b=p_b$.

At $t\le k$ we seek joint density $(D_b+a Q_b)/2$. At $t>k$ we seek $(D_b+ab h\cos(\alpha-\beta))/2$. Their integrals give (1). On $[0,A]$ only the first response is needed, and on $[K,1]$ only the second. On $[A,K]$ Bob has to support either choice without knowing $k$. This is the compatibility constraint.

## 4. A three-column allocation

Set $L=11/7>\pi/2$, $f=s d(t)$, and take
$$
 R(t)=\max\left\{1,\ f,\ \frac{c+\sqrt{1+f^2}}2,\
 \min_{0\le v\le L-1}\left[vc+\sqrt{(1-v)^2+(1+v)^2 f^2}\right]\right\}.
 \tag{3}
$$
This continuous envelope is independent of Bob's input. We have $D_++D_-\le R$. If both maxima select $|Q_b|$ their sum is $\max(c,|z|)$. If both select $h$ the sum is at most $f$. In a mixed case use $|z|+f u(z)\le\sqrt{1+f^2}$.

On a middle layer of unit thickness take three shared labels $i=+1,-1,0$ with masses
$$
 m_\sigma=(R+\sigma c)/2\quad(\sigma=\pm1),\qquad m_0=(L-1)R .
$$
Independently draw a uniform angle $\phi$. Bob's base table is
$$
 U_{\sigma b}=(D_b+\sigma Q_b)/2,\qquad
 U_{0b}=(L-1)D_b,\qquad U_{i0}=m_i-U_{i+}-U_{i-}.
$$
Here 0 denotes erasure. The entries are nonnegative since $Q_++Q_-=c$ and $D_++D_-\le R$. Seek a correction $J$ with zero row sums, column sums $(Lh,-Lh,0)$ and $|J_{ij}|\le U_{ij}$. Then Bob samples $j$ with probabilities
$$
 (U_{ij}+J_{ij}\operatorname{sgn}\cos(\phi-\beta))/m_i.
 \tag{4}
$$
Zero-mass rows are omitted.

**Allocation lemma.** The largest possible correction with column sums $(g,-g,0)$, $g\ge0$, is $\min(G_+,G_-)$, where
$$
 G_b=\sum_i\min(U_{ib},m_i-U_{ib}).
$$
The two upper bounds follow from the entry bounds and zero row sums. First transfer $\min(U_{i+},U_{i-})$ from minus to plus in each row. The remaining room for a positive correction from column 0 is $\min((U_{i+}-U_{i-})_+,U_{i0})$. The remaining room to transfer from minus to 0 is $\min((U_{i-}-U_{i+})_+,U_{i0})$. These occur on disjoint sets of rows. The respective sums plus the first transfer are $G_+$ and $G_-$. Fill both sets up to the smaller extra sum in fixed row order. The net correction in column 0 is zero. Rescaling realizes any smaller $g$. This prescription is measurable.

For either $b$, expanding the two row minima for the polar labels gives
$$
 \min\{D_b,R-D_b,(R-|z|)/2\}.
$$
The row for label 0 adds $(L-1)\min(D_b,R-D_b)$. Put $w=|z|$ and $D_*=\min_bD_b=\max(h,|c-w|/2)$. Both $D_b$ and $R-D_b$ are at least $D_*$. Hence $G_b\ge Lh$ follows if
$$
 R\ge w+2Lh-2(L-1)D_*.
$$
The right side is at most
$$
 vc+(1-v)w+(1+v)f\sqrt{1-w^2}
 \le vc+\sqrt{(1-v)^2+(1+v)^2 f^2}
$$
for every $v\in[0,L-1]$. Use $D_*\ge h$ with weight $L-1-v$ and $2D_*\ge w-c$ with weight $v$. This proves sufficiency of (3).

For $k\ge t$ Alice returns the shared label. For $k<t$ she ignores it and returns the sign of $\cos(\phi-\alpha)$ with probability $\pi|\cos(\phi-\alpha)|/(2L)$, erasing otherwise. This averages to $1/L$. By a half-turn and a semicircle integral, respectively,
$$
 \mathbb{E}|\cos(\phi-\alpha)|\operatorname{sgn}\cos(\phi-\beta)=0,\qquad
 \mathbb{E}\cos(\phi-\alpha)\operatorname{sgn}\cos(\phi-\beta)=(2/\pi)\cos(\alpha-\beta).
$$
In the polar case averaging (4) leaves $U_{ab}$. In the angular case the column totals $LD_b$ and $bLh$ yield exactly the second density in §3. Total mass is $LR$, Bob's conclusive marginal is $LD_b$, and Alice's is $(R+a c\mathbf{1}_{t\le k})/2$.

## 5. Two pooled ends of the interval

**Lower end.** Use mass $A$ with two polar labels $\sigma$ of masses $A(1+\sigma c)/2$. On label $\sigma$ assign Bob conclusive joint masses
$$
 [p_b-T_b(A)+\sigma A Q_b]/2.
$$
Alice returns $\sigma$. Bob erases any row remainder. Each joint mass is nonnegative by $D_b\ge |Q_b|$. Since $D_++D_-$ is nondecreasing and has integral one, its integral on $[0,A]$ is at most $A$. This proves both row constraints after pooling, even when the pointwise bound by one fails. In particular $\sum_b T_b(A)\ge1-A$.

**Upper end.** We need the following maximum over Bob's input.
$$
 B(x)=\max_z\sum_b T_b(x)=
 \begin{cases}
 1-x c,&c\ge x,\\
 s u(x),&c\le x .
 \end{cases} \tag{5}
$$
By symmetry take $z\ge0$ and initially $c,z<1$. The ratio $(c+z)/(1+cz)$ is at least $|c-z|/(1-cz)$ and increases with $z$. If both columns take the first branch of (2), the sum is $1-x\max(c,z)$. If both take the second it is $s u(x)u(z)$. In a mixed case it is
$$
 [1-xc+(c-x)z+s u(x)u(z)]/2 .
$$
When $c\ge x$ the first branch applies to the plus column throughout. Cauchy–Schwarz and $(c-x)^2+s^2u(x)^2=(1-xc)^2$ bound the mixed expression by $1-xc$. When $c<x$, the sum starts on the two second branches, then the mixed expression decreases, and the final two first branches have $z\ge c$ and sum $1-xz$. Continuity at the transitions proves the maximum is at $z=0$ in both cases. The endpoints follow by continuity. Also $T_b(x)\le p_b u(x)$ since the first branch is bounded by $p_b(1-x^2)$ and $H\le p_b$ on the second.

Use mass $LB(K)$ with Alice's angular response. Bob's conclusive probabilities are
$$
 [T_b(K)+b H u(K)\operatorname{sgn}\cos(\phi-\beta)]/B(K).
$$
Erase the remainder. This is feasible by (2), (5) and $T_b(K)\ge\int_K^1h\,dt=H u(K)$. Skip a block of mass zero. The same angular averages give the integrated density in §3.

Put $S=A+\int_A^K R(t)\,dt+B(K)-1$. The mass bounds show $S\ge0$. Alice's conclusive marginal is $P_a+S/2$, Bob's is $p_b+(L-1)T_b(A)$. Since joint clicks already sum to (1), the first measure has the following totals in our units.

| Quantity | Mass |
|---|---|
| Total | $A+L(1+S-A)$ |
| Alice sign $a$, Bob erased | $S/2$ |
| Bob sign $b$, Alice erased | $(L-1)T_b(A)$ |

## 6. A complementary measure and normalization

Let $e=(0,0,1)$, $M=\operatorname{diag}(s,s,1)$, and let $x,y$ be the axes of Alice and Bob with Bob's reflection understood. Against uniform probability on unit vectors $n$ take the density and response numerators
$$
 F(n)=2(c n_z+\|Mn\|),\qquad f_b(n)=2[(ce+bMy)\cdot n]_+ .
$$
In fact $\sum_b f_b=2(c n_z+\max(|c n_z|,|y\cdot Mn|))\le F$. Alice always returns the sign of $n\cdot x$, and Bob returns $b$ with probability $f_b/F$ or erases. Null sets can be assigned arbitrarily.

For a vector $v$, the uniform averages of $(v\cdot n)_+$ and $(v\cdot n)_+\operatorname{sgn}(x\cdot n)$ are $\|v\|/4$ and $v\cdot x/4$, respectively. These follow by projection onto the uniform axial coordinate and a half-turn $n\mapsto-n$. Using $\|ce+bMy\|=1+bc z$ recovers (1). The unused density $F-\sum_b f_b$ is even. The second measure therefore has Alice-only mass $D/2$ per sign, zero Bob-only mass and total mass $1+D$, where
$$
 D=2\int_0^1\sqrt{1-c^2+c^2 t^2}\,dt-1
 \le 1-2c^2/3 .
$$
Use $\sqrt{1-r}\le1-r/2$ for the bound.

Mix the first and second measures with coefficients $\lambda,1-\lambda$, $0\le\lambda\le1$. Sufficient conditions are
$$
\begin{aligned}
 \lambda(L-1)u(A)&\le\delta,\\
 \lambda S+(1-\lambda)(1-2c^2/3)&\le\delta(1-cK),\\
 \lambda(L-1)S&\le\delta^2 .
\end{aligned}\tag{6}
$$
Indeed put $E=\lambda S+(1-\lambda)D$. Add an Alice-only block of mass $\delta-E$, distributing $\delta P_a-E/2$ to sign $a$. Add a Bob-only block of mass $\delta-\lambda(L-1)(1-A)$, distributing $\delta p_b-\lambda(L-1)T_b(A)$ to sign $b$. Erase any remainder. The first two lines of (6), the tail bound and $\sum_b T_b(A)\ge1-A$ make these allocations valid for every input. The total mass now falls short of $(1+\delta)^2$ by exactly
$$
 \delta^2-\lambda(L-1)S .
$$
Use this mass for double erasure. Scaling by $\eta^2$ gives a probability measure with all nine entries correct, including simultaneous failure.

## 7. Certifying the parameters

There is a [hand proof](analytic.md) of (6) for both principal belts starting at zero. For all ten intervals [verify.py](verify.py) encloses the full continuum using integer square roots and rational arithmetic. It takes $\lambda$ to be $\min(1,\delta/((L-1)u(A)))$ rounded down to a multiple of $10^{-8}$, and checks the first inequality squared.

Partition $c$ and the middle thresholds into cells of width $1/2000$. The input endpoints are all grid points. For a rectangle use $f^2\le(1-c_-^2)t_+^2/(1-t_+^2)$. For the last term of (3) any fixed $v\in[0,4/7]$ in the cell gives an upper bound, evaluating $vc$ at $c_+$. The code clips a rational trial value to this interval. Every upper square root is enclosed using $\lfloor\sqrt{\lfloor n/d\rfloor}\rfloor+1$ in integer units. For $t_+\le1/\sqrt2$, the second and third terms are at most one since $f^2\le1-c^2$ and $2-c\ge\sqrt{2-c^2}$. For $t_+\le1/3$ use $v=1/3$ and $(3-c)^2\ge6-2c^2$ to get $R=1$.

Sum the upper bounds times the threshold step. In (5) use $c_-$ since $B(K)$ is nonincreasing in $c$. In the second line of (6) use $c_-$ on the left for the spherical bound and $c_+$ on the right. All lower margins in [the output](checks.txt) for the last two inequalities are strictly positive. This completes the proof of Theorem 1. The separate numerical reconstruction is a diagnostic only.

## 8. An obstruction specific to this construction

Set $c=3/5$, $s=4/5$ and allow $k=0,1$ on both sides. In the full interval $[0,1]$ the polar and equatorial Bob inputs already require $R\ge\max(1,s d(t))$. Hence $S\ge\sqrt{41}/5-1$. Even if one pools layers between available inclinations $0,3/5,4/5,1$, keeping the response accounting of §§3–6, the polar bound up to $4/5$ and the equatorial bound above it give
$$
 1+S\ge4/5+(4/5)u(4/5)=32/25 .
$$
For the input pair at the poles, twice the sum of the two rare single-click entries may cost at most $2\delta(1-c)=68/165$ at $33/50$. The first measure costs at least $7/25+8/35$. The second costs $D\ge 1-c^2$, by the tangent bound $\sqrt{1-c^2+c^2t^2}\ge1-c^2(1-t)$ at $t=1$. Both exceed the budget, and swapping the parties preserves the sum.

This obstruction keeps the full spherical density $F$ and the specified allocation. Other measures can escape it. [Theorem 2](caps.md) constructs one explicitly at these inclinations, with a strictly positive radius of variation of every setting.
