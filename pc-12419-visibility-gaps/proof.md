# A finite-setting comparison between all qubit measurements and binary projectors

Denis Titov · Independent researcher · [PC-12419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12419)

## 1. Result

Let $A_k$ denote the depolarizing visibility guaranteed for **every** list of $k$ finite qubit POVMs. Let $P_k$ denote the same threshold for binary rank-one projective measurements. Write
$$
 g(x)=\frac{x}{82+178x},\qquad
 c_j=\frac{2}{\pi}\frac{\binom{2j}{j}}{4^j(2j+1)},\qquad
 B_k=\frac1k+\sum_{2j+3<k}c_j\left(\frac1{2j+3}-\frac1k\right).
$$

**Theorem.** For all $k\ge2$,
$$
 P_k-\tfrac12\ \ge\ A_k-\tfrac12\ \ge\
 g(P_k-\tfrac12)\ \ge\ g(\sqrt{B_k}-\tfrac12),\qquad
 B_k\ge \tfrac14+\frac{1}{3\pi k^{3/2}}.
$$
Thus the two gaps have the same order up to absolute factors, whatever the sharp projective rate may be. In particular the general gap is $\Omega(k^{-3/2})$. The bound using $B_k$ improves the inverse-square guarantee of [#3273](https://github.com/OpenRSI-Foundation/physics-commons/issues/3273) for every $k\ge28$. Keep the earlier bounds for smaller $k$. The [dimension extension](dimensions.md) proves a separate strict gap above the all-settings limit for every finite dimension. This partial answer leaves the sharp thresholds and extremizers open.

## 2. Dual form and contact directions

Use $X=aI+v\cdot\sigma$ and the real pairing $\operatorname{Tr}(XY)/2$. For arbitrary Hermitian outcome tests $(a_i,v_i)$ the maximum total payoff against one POVM is
$$
 \min_z \max_i (a_i+|v_i-z|).
$$
Indeed the dual minimizes half the trace of a common Hermitian upper bound. A sufficiently large scalar strictly dominates all tests, and the uniform POVM is strictly feasible. The minimum is attained by coercivity. For a compatible list, optimize instead over its parent on tuples, with tests equal to the sums of the selected tests. For arbitrary measurements followed by depolarization the adjoint sends $v$ to $\eta v$, leaving $a$ alone.

Fix $0<\eta\le1$. If compatibility fails for some list, strict separation from the compact convex set of compatible lists gives a larger payoff for the unrestricted noisy optimization than for the parent. For each setting $i$ put
$$
 b_i=\min_z\max_a (a_{ia}+\eta |v_{ia}-z|)
$$
where $a_{ia}$ denotes the scalar test coefficient, and choose a minimizing centre $z_i$. For active outcomes write $v_{ia}-z_i=r_{ia} u_{ia}$ with unit $u_{ia}$ when $r_{ia}>0$. If a zero radius is active, retain just that outcome as a zero term. Otherwise the active directions surround zero, by the convex subgradient condition (a strict separating direction would decrease the maximum). Discard all inactive outcomes. With
$$
 f_i(w;\eta)=\max_a r_{ia}(u_{ia}\cdot w-\eta)
$$
on the retained list, strict separation implies for some vector $z$ that
$$
 \sum_i f_i(w;\eta)<z\cdot w\quad (|w|=1). \tag{1}
$$
Indeed take the optimal parent dual centre minus $\sum_i z_i$, use $a_{ia}=b_i-\eta r_{ia}$ on active labels and maximize each term independently at fixed $w$. At least one nonzero setting remains. The zero terms can be dropped.

For later use the exact binary threshold is
$$
 P_k=\min_{\sum a_i=1,\ a_i\ge0,\ |u_i|=1}
 \max_{|w|=1}\sum_i a_i |u_i\cdot w|. \tag{2}
$$
For a fixed list of noisy projectors with directions $n_i$, record just the vector parts of the binary differences. The support function of those compatible lists at vector tests $v_i$ is $\max_{\epsilon_i=\pm1}|\sum_i\epsilon_i v_i|$. The upper bound follows from the parent dual, and measuring in the maximizing direction and returning a sign string or its negative attains it. Any scalar biases can be removed without changing vector differences by averaging the parent with its sign-reversed relabelling and Bloch inversion $aI+v\cdot\sigma\mapsto aI-v\cdot\sigma$ applied to each effect. This linear inversion preserves positivity on single qubits. Thus membership for unbiased differences is equivalent to all the support inequalities. Maximizing the noisy payoff over $n_i$ yields $\eta\sum |v_i|$, proving (2). Zero weights allow unused slots.

## 3. The angular surplus of one setting

Suppress $i$, put $R=\max r_a$, $m=\min r_a>0$, $D=\max_{a,b}|u_a-u_b|$, and use probability area $dw$ on the unit sphere in three dimensions. Define
$$
 \Delta=\int f(w;1/2)\,dw,\qquad h(w)=\max_a u_a\cdot w .
$$
We claim
$$
 \Delta\ge m(1/D-1/2),\qquad
 \Delta\ge (R-9m)/16,\qquad R(1-D/2)\le18\Delta. \tag{3}
$$

First $h\ge0$. Divide the sphere by the maximizing direction for $h$, choosing just one copy of each coincident point. In the cell of $u_a$ the integral of $u_a\cdot w-1/2$ is nonnegative. Indeed the cell lies in its closed hemisphere, and on any meridian from $u_a$ it is an initial interval $0\le\theta\le\theta_*$ up to boundaries, by the homogeneous linear inequalities defining the cell. The unnormalized radial integral is
$$
 \int_0^{\theta_*}(\cos\theta-1/2)\sin\theta\,d\theta
   =\tfrac12\cos\theta_*(1-\cos\theta_*)\ge0 .
$$
Use that particular branch as a lower bound for $f$ before integrating and replace its radius by $m$ **after** integrating. This gives $\Delta\ge m(\int h-1/2)$.

Choose independent $U,V$ with a common law on the contacts of mean zero. For any scalar random variable in an interval of length $L$ the expected absolute difference of two independent copies is at most $L/2$, by integrating $2F(1-F)$ for its distribution function. For projections onto $w$ the interval length is $h(w)+h(-w)$. Angular averaging gives
$$
 \int h\ge\tfrac12\mathbb E|U-V|\ge \frac{\mathbb E|U-V|^2}{2D}=\frac1D.
$$

For the second inequality keep only the largest and smallest radii. The integral of the maximum of their affine functions is minimized when their directions coincide. Indeed the half-sum integrates to $-(R+m)/4$, and the absolute difference term averages a convex function of a symmetric uniform variable scaled by $|Ru-mv|$. This average is even convex in the scale and is smallest at the smallest possible scale $R-m$. With coincident directions and $s$ uniform on $[-1,1]$ the mean of $\max(R(s-1/2),m(s-1/2))$ is $(R-9m)/16$. Finally
$$
 R(1-D/2)\le [16(1-D/2)+9D]\Delta=(16+D)\Delta .
$$

## 4. Transfer of a projective gap

Set $\eta=1/2+t$ in (1), $t\ge0$, and normalize $\sum_i R_i=1$. Since changing visibility by $t$ lowers the envelope by at most $tR_i$, integration gives $\sum_i\Delta_i<t$. This already excludes $t=0$.

For each setting select contacts $u,v$ at distance $D_i$, with radii $r,s$. Put $T_i=(r+s)/2$ and $b_i'=(ru-sv)/2$. Then
$$
 |b_i'|\ge T_i D_i/2,\qquad
 \tfrac12(f_i(w;\eta)+f_i(-w;\eta))\ge |b_i'\cdot w|-\eta T_i.
$$
The first follows by squaring, the second by using the two contacts in either order. Thus $T=\sum T_i\ge\sum m_i\ge(1-16t)/9$ and $\sum |b_i'|\ge T-18t$ by (3). Add (1) at opposite directions and apply (2) to get
$$
 P_k(T-18t)<\eta T .
$$
Writing $x=P_k-1/2$, if $0\le t<x$ we have $(x-t)(1-16t)<162 P_k t$, whence $x<(82+178x)t$. If $t\ge x>0$, the claimed bound is automatic. By separation and closure this proves $A_k\ge1/2+g(x)$, and $A_k\le P_k$ follows by inclusion.

## 5. A positive series for an averaged sign test

For any choice in (2), let $R_*$ be its maximum. Choose a uniform random direction $w$ and use the signs of $u_i\cdot w$. Every signed sum has norm at most $R_*$. Two signs disagree with probability $\arccos(u_i\cdot u_j)/\pi$, by planar angular projection. Hence for independent $U,V$ drawn from the weighted list and $s=U\cdot V$,
$$
 R_*^2\ge\mathbb E[(2/\pi)s\arcsin s]
     =\sum_{j\ge0} c_j\mathbb E s^{2j+2}.
$$
The Taylor series is nonnegative termwise and $\sum c_j=1$. Every power moment of order $2l$ here is at least $\sum a_i^2\ge1/k$ by diagonal terms. It is also at least $1/(2l+1)$. Indeed the squared norm of the difference of the empirical and uniform moments of $u^{\otimes 2l}$ is $\mathbb E s^{2l}-1/(2l+1)$ by rotational invariance. Taking both bounds gives precisely $R_*^2\ge B_k$.

The uniform average of $(2/\pi)s\arcsin s$ is $1/4$ by integration on $[-1,1]$. In the excess over this value keep only $j\ge k$. For $j\ge1$, $\binom{2j}{j}/4^j\ge1/(2\sqrt j)$ by induction using the ratio $(2j+1)/(2j+2)$. For $j\ge k$ the moment gain is at least $1/(2k)$ and $2j+1\le3j$. Thus the excess is at least
$$
 \frac{1}{6\pi k}\sum_{j\ge k}j^{-3/2}\ge\frac1{3\pi k^{3/2}} .
$$

## 6. Finite comparison

For $k\ge512$, set $y=\sqrt{1/4+1/(10k^{3/2})}-1/2$. Then $0<y<0.001$ and $g(y)>1/(840 k^{3/2})$ by rationalization. This exceeds $1/(16(3k^2-5k+3)-2)$ since its denominator is at least $47k^2$ and $47\sqrt{k}>840$. For $28\le k<512$ the [rational check](check.py) uses the finite sum, lower and upper bounds on $\pi$ and squares positive numbers to remove the radical. At $k=100$ the guaranteed gap exceeds $0.00000415$, compared to less than $0.00000212$ from that earlier formula.
