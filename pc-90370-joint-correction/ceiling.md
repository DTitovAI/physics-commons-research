# Why reoptimizing the scalar slope and the constant cannot reach the benchmark

Use the notation of the [proof](proof.md). Suppose the pointwise inequality
$|\dot V|\le c$ holds on **all** normalized states and admissible controls, for
$V=\Phi(q)-k\Re W$ with $\Phi$ absolutely continuous and $k$ any real constant. Then

$$
 |\Phi(1)-\Phi(-1)|<2.60 .
$$

This also limits any such proof with the stronger right side in (1). It is a ceiling on this particular certification strategy. It places no upper bound on the cost of an actual pulse.

## Testing the differential

It suffices to bound the signed difference since the class is invariant under negation. Take real states with $r_i=\sqrt p$, $g_i=\sqrt{1-p}$, $G=\sqrt{1-y}$, $b_i=\sqrt{y/2}$ and $h_i=1$. Change the sign of the entire joint state to test the opposite overlap. These are legitimate tests of an inequality on the full state space, even if they are unreachable from the initial state. They give

$$
 |q|=(1-p)\sqrt{1-y}+\sqrt{2p(1-p)y}.
$$

With the positive sign $2\dot q=-p\sqrt{2y}$, and
$2\Re\dot W=p\sqrt{2y}[1-3y/2+\sqrt{y(1-y)(1-p)/(2p)}]$. Both derivatives reverse with the sign. For almost every tested $q$ this forces

$$
 \Phi'(q)\le\frac{2p+y}{2\sqrt{2y}\,p}
  +k\left(\frac32 y-1-\sqrt{\frac{y(1-y)(1-p)}{2p}}\right). \tag{5}
$$

Choose $y=2p/(1+p)$, so $\xi=|q|=\sqrt{1-p^2}$. The terms in (5) become $F_0=(2+p)/(2\sqrt{p(1+p)})$ and $kL$ with $L=3-5/(1+p)$. Integration gives

$$
 2\int_0^1 F_0\,d\xi=\pi(3/2-1/\sqrt2)<2.491,\qquad
 2\int_0^1 L\,d\xi=16-5\pi>0.
$$

For the first identity substitute $p=\sqrt{1-\xi^2}$. The integral becomes
$\int_0^1\sqrt{p/(1-p)}(1+1/(1+p))\,dp$, evaluated by $p=\sin^2\theta$ and then $\tan\theta$. For the second use $\xi=\sin\theta$, giving $\int_0^1 (1+p)^{-1}d\xi=\pi/2-1$. This suffices if $k\le0$.

## A second set of test states

For $k\ge0$ replace only $0\le\xi\le2/5$ by tests at $y=2/3$. Varying $p$ from $1$ down to $9/10$ covers the interval by continuity since the last value is $7/(10\sqrt3)>2/5$. The coefficient of $k$ is now nonpositive. In the replaced interval the old coefficient was at least $3-5/(1+\sqrt{21}/5)$, so the new integrated coefficient is at most

$$
 16-5\pi-\frac45\left(3-\frac5{1+\sqrt{21}/5}\right)<0 .
$$

The new constant term there is at most $(\sqrt3/2)(37/27)$ while $F_0\ge3/(2\sqrt2)$, by monotonicity in $p$. The entire endpoint difference is therefore bounded by

$$
 \pi(3/2-1/\sqrt2)+\frac45\left(\frac{37\sqrt3}{54}-\frac{3}{2\sqrt2}\right)<2.60 .
$$

For example, $3.14159<\pi<3.14160$ and square-root enclosures to five decimal places suffice. An additional state variable or a restriction to a proved reachable family would change the method.
