# The short action of the lifted retrograde orbit

[Physics Commons PC-2878](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2878) · Denis Titov

## Claim and dependence on previous work

For either bounded component of the planar circular restricted three-body problem, at every strictly subcritical energy and every positive mass split, the simple lifted Birkhoff retrograde orbit uniquely minimizes the action on the Levi–Civita three-sphere, up to phase. Its transverse index in the disk trivialization is three.

The action comparison is the proposed new result. The proof uses the following inputs from [U. Kandel, arXiv:2612.30195v2](https://arxiv.org/abs/2612.30195v2), denoted by K throughout. The reliance on a recent computer-assisted preprint is material. Its own interval proofs are separate from the certificate here.

* K, Proposition 3.8, Lemma 3.13 and `3.7 give the symmetric binding $B$, its size estimates below and one negative Levi–Civita turn per period.
* K, Proposition 3.6 gives strict positive rotation of an exterior angle where $|u|/k\ge1/10$ and at collisions. K, Theorem 4.1(2) gives uniqueness for collision-free monotone clockwise motion of one or two physical turns. We use the latter **after** bounding the turn count.
* K, Theorem C gives the index of $B$ directly. K, Theorem 4.1 also supplies nondegeneracy. No implication from index to least action is assumed.

See [Joung and van Koert, Theorems 1.2 and 3.6](https://arxiv.org/abs/2407.19159) for a validated symmetric short-orbit comparison on a specified parameter range. [Liu and Salomão](https://arxiv.org/abs/2612.32098) study dynamical convexity and global sections. Here there is no symmetry assumption on a competitor.

The argument separates high and low angular momentum. A tidal torque bound charges a definite action for a round trip between them. The two regions can therefore use **different** winding angles. In the exterior, adding the derivative of a bounded virial quantity makes a pointwise comparison possible.

## 1. Scaling and identities

Use units with total mass, separation and angular speed one. Move the chosen primary of mass $m^3$ to zero, with $0<m<1$, and the other of mass $c=1-m^3$ to $-1$. For Jacobi constant $C$ put
$$
 \Gamma=(C-c^2-2c)/m^2=k^2/4-4/k,\quad v=4/k,\quad a=16/k^3=v^3/4.
$$
Use the unique positive $k$. The subcritical condition is
$$
 \Gamma>\min_{0<d<1/m} G(d),\qquad G(d)=2/d+d^2(1+2c/(1-md)).
$$
This follows by restriction to the ray towards the other primary, as in K, ``2–3. The minimum is at $d_L<1$ by strict convexity and the derivative at one. Since $G\ge3$, we have $k>4$.

In the notation $z,w$ of K, (5), use complex plane vectors
$$
 q=mkz/\sqrt{8m^3},\qquad p=w/\sqrt{8m^3},\qquad
 r=|q|^2,\quad L=q\wedge p,\quad h=1+2L,\quad A=ar,\quad Z=cA^2.
$$
Here $q\wedge p=\operatorname{Im}(\bar q p)$. The physical relative position is $z^2=x e^{i\phi}$ with $x=mv^2r/2,\ \phi=2\arg q$. Set
$$
 f=( (1+2x\cos\phi+x^2)^{-1/2}-1+x\cos\phi)/x^2,\quad
 g=2f+x f_x,\quad f_0=(1-x)^{-1},\quad g_0=f_0^2+f_0 .
$$
Use continuous radial limits. The Hamiltonian of K divided by $8m^3$, in the new canonical variables and rescaled time, becomes
$$
 \mathcal H=\tfrac12(|p|^2+r-1)-ar(L+1/2)-rZf=0.
$$
The original action is $8m^3/(mk)$ times the action used here. Translations of the momentum add an exact form. We work with twice the scaled action $\int D\,dt$. In particular the time change causes no period/action ambiguity.

For $r>0$ write $p/q=X+iy$ and $s=y-A$, and define $U=X^2+s^2$. Hamilton's equations and the energy identity give
$$
 \dot q=p-iAq,\quad
 \dot p=(-1+ah)q-iAp+2Z(f+g+i f_\phi)q,\quad
 U=1/r-1+a+A^2+2Zf .
$$
In particular $\dot{\arg q}=s$. By direct substitution,
$$
 \begin{split}
 D&=p\cdot\dot q-q\cdot\dot p=1-2AL-2rZg, \qquad
 \dot h=4rZ f_\phi,\\
 V&=(q\cdot p)^{\cdot}=1-2r+2A+4AL+2rZ(2f+g)
   =2r(U+As)-D,\\
 w_+&=|p+iq|^2=(1+A)h+2rZ f,\quad w_-=|p-iq|^2=1+Ah-2L+2rZf .
 \end{split} \tag{1}
$$
The contact density $D$ is positive by K, Lemma 2.2. The equations at $q=0$ extend in Cartesian coordinates.

### Angular bounds

Taylor's supporting line for $(1+t)^{-1/2}$ gives $f\ge-1/2$. As in K, Lemma 3.3, expand
$$
 f=\sum_{n\ge2}(-x)^{n-2}P_n(\cos\phi),\qquad
 P_n(\cos\phi)=\sum_{l=0}^n b_l b_{n-l}e^{i(2l-n)\phi},\quad
 b_l=4^{-l}{2l\choose l}.
$$
The weights at each degree are nonnegative and sum to one by the binomial series. Thus $f\le f_0$ and $|g+i f_\phi|\le g_0$ since the multipliers $n-(2l-n)$ are nonnegative and average to $n$. Also $|f_\phi|\le3g_0/4$. Indeed the mean absolute frequency for $n=2,\ldots,7$ is at most $3n/4$ by the displayed finite sum. For $n\ge8$ the second moment is $P'_n(1)=n(n+1)/2\le9n^2/16$.

For the interval proof we use the following lower bound for $C_1g+F_1 f+P_1 f_\phi$. Put $t=2C_1+F_1$. Then
$$
 \mathcal L(C_1,F_1,P_1)=\tfrac14t-\tfrac34\sqrt{t^2+4P_1^2}
 -(g_0-2)\sqrt{\max\{C_1^2,(C_1+F_1/3)^2\}+P_1^2}.
 \tag{2}
$$
The first two terms minimize the degree-two contribution exactly. At degree $n\ge3$ pair opposite frequencies and bound each sinusoid by its amplitude. The absolute frequency is at most $n$ and $C_1+F_1/n$ lies between the two endpoint values. Summing the degree weights $nx^{n-2}$ proves (2).

### Control of the outer turning point

Put $Y^2=1/r-1+a+A^2+2Z f_0$. The allowed radii of this component lie at or below the first positive zero $r_0$ of $P=rY^2$. Indeed $U\le Y^2$ and on the ray towards the companion equality holds. With $d=v^2 r/2$ one has $Y^2=v^2(G(d)-\Gamma)/4$, so this zero is simple and precedes $d_L$. Thus $x<1$. Put $\gamma=2Zg_0$ and $Q=-P'=1/r-2A^2-\gamma-Y^2$. The formula
$$
 P=1-(1-a)r+a^2r^3(1+2c f_0)
$$
shows $P''>0$ and increasing. In particular $Q>0$. At the root, $2A^2+\gamma<1/r_0$, while $g_0\ge2f_0$. Hence $r_0(1-a)=1+r_0(A^2+2Zf_0)<3/2$ and $r_0<2$.

The bound needed uniformly as the two turning points coalesce follows by integrating $-(Q^2)'=2QP''$ to $r_0$. Since
$$
 P''(r)\ge6a^2 r(1+c g_0),
$$
by differentiating the series for $r^3 f_0$ termwise, we get
$$
 Q^2\ge2P''(r) P(r)\ge(12 A^2+6\gamma)Y^2 .
$$
Writing $k_*=\sqrt{6/r+3Y^2}$, completion of the square yields
$$
 Q\ge Y(k_*-3Y),\quad
 0\le\gamma\le g_*:=1/r-2A^2+2Y^2-Y k_*,\quad
 Y k_*\le 3/r-2+2a. \tag{3}
$$
For the last bound use $2Z f_0\le\gamma/2$. For $r\ge3/2$ this implies $Y\le 2a\sqrt{r/6}< ar$, hence $y>0$. Finally $c f_0\le 3$ since $x\le m$. This gives
$$
 1/r-1+a+A^2\le Y^2\le1/r-1+a+7A^2 .
$$

## 2. An upper budget for the binding

Define $M=1+a/25+2a^2/5\le1.035$. We claim that $\int_B D\,dt\le 2\pi M$. In K's variables $t_0=|p/q+i|=|u|/k$. On $B$, $t_0\le0.03$. Moreover
$$
 t_0^2\le (9/160)a.
$$
For $k\le10$ this follows from $a\ge0.016$, and for $k\ge10$ K, Lemma 3.13 gives $t_0\le130/k^5$. By (1),
$$
 1+2ry=h=(rt_0^2-2rZ f)/(1+A),\qquad h\ge-rZ.
$$
Thus $1.94r\le1+r^3/16$, which implies $r<21/40$ on $[0,2]$ by monotonicity. Also $y\le-0.97$. The integral of $D$ on a closed orbit equals that of $2p\cdot\dot q$. Per unit of $-\arg q$ the latter equals
$$
 2r\left(-y+\frac{X^2}{A-y}\right)
 \le 1+2rZ f_0+r t_0^2\left(\frac2{0.97}-\frac1{1+A}\right)
 \le M .
$$
Indeed $2(21/40)^3/(1-21/80)<2/5$ and $(21/40)(9/160)(2/0.97-1/(1+21/160))<1/25$. Now integrate over one turn.

## 3. Three comparisons

Here are the estimates used in the proof. The finite interval certification, including the limiting saddle regime, is given in `4 and [check.cpp](check.cpp). Define $b=41/100$,
$$
 \omega_+=\frac{d}{dt}\arg(p+iq),\qquad
 \omega_-=-\frac{d}{dt}\arg(p-iq).
$$

1. When $h\ge1/20$, $D+ba V>M\omega_+$.
2. When $h\le4/5$, $D>(53/100)\omega_-$.
3. For $i=5,\ldots,79$ and $i/100<h<(i+1)/100$,
$$
 D>B_i|\dot h|,\quad B_i=\frac{170}{6+i}\ (i<60),\qquad
 B_i=\frac{145}{6+i}\ (i\ge60).
$$

If a periodic orbit stays in the exterior $h\ge1/20$, then $\omega_+>0$. To see this, $t_0\le1/10$ would imply $1.8r\le1+r^3/16\le1+r/4$, thus $r\le20/31$ and $h\le r(0.01+r^2/16)<1/20$. Therefore K, Proposition 3.6 applies, including the collision circle. Its angle is ours since its complex coordinate $w+imkz$ is a positive constant times $p+iq$. Over a period the winding is at least one, and the integral of $V$ vanishes. Comparison 1 puts this orbit strictly above the binding budget.

If the orbit visits both $h<1/20$ and $h>4/5$ it crosses each intervening bin in both directions. By comparison 3 and total variation,
$$
 \int D\,dt\ \ge 2\sum_{i=5}^{79} B_i/100>2(3.49)>2\pi M.
$$

Every remaining orbit lies in $h\le4/5$, so $L\le-1/10$, it avoids collisions, and $s<0$. The complex number $(p-iq)/q$ stays in the lower half-plane. Hence the integral of $\omega_-$ equals the clockwise angle swept by $q$. Two or more turns cost more than $2\pi M$ by comparison 2. One turn gives exactly two clockwise turns of the physical position. Its primitive projected orbit makes one or two, with negative angular velocity everywhere. K, Theorem 4.1(2) identifies it with the retrograde orbit. The single turn upstairs is precisely $B$. This proves the claim, including uniqueness and the exclusion of iterates.

## 4. Interval proof of the comparisons

### Low radii, including the limit of large Jacobi constant

Use the box $0\le r\le3/2,\ 0\le v,m\le1$. Here $Y^2\le1/r-1+a+7A^2$ gives $rY^2<1.36$. Thus $|L-rA|\le rY$ implies $-2<L<3$. The additional constraints are
$$
 z_0=rY^2=1-r(1-a-A^2-2Z f_0)\ge0,\qquad
 (rX)^2\le u_0=r z_0-(L-rA)^2.
$$
Use $\sqrt{u_0}$ as an upper bound for $|rX|$, and $-1\le 2f\le2f_0$ in the intervals for $w_\pm$ in (1). Also $w_+\ge(r+L)^2/r$ for $r>0$.

In the code `setup` bounds the critical constant from below. For each of 256 equal bins of $m$ replace $m,c$ in $G$ by their respective lower bounds on that bin. The resulting convex function minorizes $G$ on $(0,1]$. Its tangent at any trial $d\in[1/2,1)$ is bounded below by its value there minus the absolute derivative there. The bisection simply chooses a trial. We discard a box only if $4<v^2(\Gamma_{\rm lower}+v)$ throughout, using the minimum lower bound of all intersected bins, or if a necessary kinematic inequality fails.

Hamilton's equations give
$$
 \omega_+=1-A-\frac{(r+L)(ah+2Z(f+g))-2ZrX f_\phi}{w_+},
 \quad
 \omega_-=1+A+\frac{(L-r)(ah+2Z(f+g))-2ZrX f_\phi}{w_-}.
$$
In the exterior substitute $h=(w_+-2rZ f)/(1+A)$. A lower bound on $(D+baV-M\omega_+)/a$ is
$$
 r-1/25-2a/5+\frac{M(r+L)}{1+A}-2rL+b(1-2r+2A+4AL)
 +2ar^2c\,\mathcal L\left(N_1-(1-ba)r,\frac{N_1}{1+A}+2bA,\frac{M\sqrt{u_0}}{w_+}\right),\quad
 N_1=\frac{M(r+L)}{w_+}.
$$
This is test 0. The normalized expression is continuous at $a=0$. At collision the unnormalized inequality also follows directly from $D=V=\omega_+=1$. For test 1 write $K_1=53/100,\ F_1=K_1(r-L)/w_-$. A lower bound on $D-K_1\omega_-$ is
$$
 1-2AL-K_1(1+A)+F_1ah+2Z\,\mathcal L(F_1-r,F_1,K_1\sqrt{u_0}/w_-).
$$
In both tests the unknown sign of $X$ is harmless by (2). Test 2 uses $D\ge1-2AL-2rZg_0$ and $|\dot h|\le3rZg_0$. The last two tests need only low radii by (3).

### High radii, including approach to the first critical value

Use $3/2\le r\le2,\ 0\le a\le1/4,\ 0\le Y\le1$ (by (3)), $s=Y\sigma,\ |\sigma|\le1$. Let
$$
 d_+=(1+y)^2+X^2,\quad
 R=(1-ba)r d_+-M(1+y),\quad \delta=\gamma-2Zg,\quad T=2Z f_\phi .
$$
Then $\delta\ge0,\ T^2+\delta^2\le2\gamma\delta$. Directly differentiating the angle or rearranging (1) gives
$$
 d_+\omega_+=(1+y)D/r+(1-A^2)s-(2A+s)U+XT,\qquad
 D/r=Q+Y^2-2As+\delta .
$$
Consequently
$$
 d_+(D+baV-M\omega_+)=
 R(Q+Y^2-2As+\delta)
 +[2bA^2d_+-M(1-A^2)]s+[2bA d_++M(2A+s)]U-MXT.
$$
The code checks $R>0$. For $Y>0$ use (3) and divide the last comparison by $Y$. With $0\le U\le Y^2$ and $X^2\le Y^2(1-\sigma^2)$ a lower bound is
$$
 \begin{split}
 &R(k_*-2Y-2A\sigma)+[2bA^2d_+-M(1-A^2)]\sigma\\
 &+\min(0,[2bA d_++M(2A+s)]Y)\\
 &-M\min\left(g_*\sqrt{1-\sigma^2},
             \frac{M g_*Y(1-\sigma^2)}{2R}\right).
 \end{split}
$$
The two final estimates use $|T|\le\gamma$ and completing the square in $\sqrt{\delta}$, respectively. Test 3 proves strict positivity with
$(1+A+s)^2\le d_+\le(1+A)^2+2(1+A)s+Y^2$. At $Y=0$ the undivided expression is $R(Q+\delta)>0$ by strict subcriticality. Thus the certificate does not assume a uniform gap from the critical energy.

### Execution and trust boundary

Compile and run [check.cpp](check.cpp) as described in [README.md](README.md). The file [check.txt](check.txt) records the output. Each test bisects closed boxes, with a failure exit for unresolved leaves. Test 0 uses $-19/40\le L\le3$, test 1 uses $-2\le L\le-1/10$, and test 2 uses $-19/40\le L\le-1/10$. Bin boundaries have no effect on the lower bound from total variation. Test 3 uses (3) and both bounds on $Y^2$.

Endpoints are integers in units of $10^{-9}$, rounded outwards with signed 128-bit intermediates. Square roots use a floating estimate only to start an integer search. Both inequalities determining the integer floor are tested by integer products. Negative lower radicands are clipped only for known nonnegative quantities. A nonpositive denominator in interval division aborts. The label `certified` is local to these inequalities. The calculation does not independently certify any of the cited theorems.
