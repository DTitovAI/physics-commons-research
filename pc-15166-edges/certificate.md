# How to audit the covering certificate

Read [the proof](proof.md) for notation. The proof programs are [check.py](check.py) and [intervals.py](intervals.py). Run **python3 -B check.py** from this directory with assertions enabled. A successful run has a final count and no error. See [checks.txt](checks.txt). Neither the finite secondary implementation nor the obstruction test is needed for this theorem.

## 1. Domain and enclosures

The scale is $S=10^{22}$. Integer endpoints represent multiples of $1/S$. One argument to I coerces an integer, two arguments specify scaled endpoints. Basic operations round out, division is only by strictly positive intervals, square roots use integer square root with one extra unit above. Squaring is ordinary interval multiplication. The root and all large-order parameters use a lower endpoint of zero when necessary.

The decreasing function $\mathrm{rel}(t)=\arctan(\sqrt t)/\sqrt t$ with value 1 at zero is evaluated at endpoints. Repeated half angles replace $t$ by $t/(1+\sqrt{1+t})^2$ with factor $2/(1+\sqrt{1+t})$. When $t\le1/32$, the alternating series through $t^{16}/33$ overestimates by at most $32^{-17}/35<1/S$. This also gives a monotone endpoint enclosure for arctangent. Machin's formula gives $\pi$. Sine through degree 25 is used only on $[0,1.1]$, with error bounded by $1.1^{27}/27!<1/S$. Cosine and arcsine are reduced to positive square roots and arctangent.

For the common half-length solve
$$
 \sum_{i<j} T_i T_j=1,\qquad T_i=\sqrt{(U^2+s_i)/(1-s_i)}.
$$
This is the cosine addition formula for the three turns. The sum is increasing in every variable. Bisection on $[0,0.58]$ brackets the root using integer lower and upper square roots for $S T_i$. An undecided step terminates with the old bounds. All positive labels are in the hyperbolic domain. If rounding an endpoint places the sum at zero length above 1, zero is still a valid lower bound for the true $U$ and such a box cannot pass the positive-length assertion. The upper endpoint 0.58 is valid even at all $s_i=0$. Implementations use $b=s/(s+U^2)$ and $w=W/C$, so an unbounded order requires no infinite-radius evaluation. Limits at $s=0$ are used to enclose the finite orders.

## 2. Stable bounds

* The function **price** is $A(U,s)$, using $x/\sin x=\mathrm{rel}(s/(1-s))/\sqrt{1-s}$. It increases in $s$ by the derivative in Section 5, valid also for $0<x\le\pi/4$. Its $U$ derivative is
$$
 \frac{U}{\sqrt{U^2+s}(1+U^2)}
 \left[\sqrt{1-s}-k_x+2k_x\frac{U^2+s}{1+U^2}\right],
 \qquad k_x=x/\sin x.
$$
The bracket is bounded below by $\cos x-k_x\cos(2x)\ge0$ since $\sin x\cos x-x\cos(2x)$ has derivative $2x\sin(2x)$. This justifies evaluating the box at opposite endpoints.

* **cost** returns $P(\mu)$ and $t_i^2$ from (6). With $r_i=t_i^2$, $X=\sqrt{r_i/(1-b-r_i)}$, the value is $\mu\arctan X-wX\,\mathrm{rel}(bX^2)$. A candidate with nonpositive certified denominator is discarded. **turn** bounds $P(1)-P(\mu)$ from below by integrating the sign of the envelope derivative $y^*(\mu)$ in the parameters. More explicitly $P(1)-P(\mu)=\int_\mu^1 y^*(v)\,dv$. For each $v$ in this interval $y^*$ increases with $b$ and decreases with $w$. Thus use smallest $b$ and largest $w$ for $\mu<1$, the reverse for $\mu>1$. If the unit-slope bound is undecidable for a whole class, the box cannot be accepted.

* For a marked class the exact gap in **marked** is $c|_{\beta=0}-P(1)$. Let $y=\arcsin(\lambda\sin x)$ and $\eta=\arctan(C\tan y)$. Since $\sin\eta=\lambda\sqrt{U^2+s}/\sqrt{1+\lambda^2U^2}$, (6) gives $P(1)=\eta-Wy=A(\lambda U,\lambda^2 s)$. Thus the gap is
$$
 G=\frac{nd_n+D-6\alpha+W[(n+1)y-\pi]}{n+1}-\eta.
$$
With $l=\sqrt{U^2+s}$, $h=1+U^2$, $h_\lambda=1+\lambda^2U^2$, the derivatives in $U$ used for a centered interval extension are
$$
 d'_n=\frac{U\cos x}{lh},\quad W'=\frac{U(h_\lambda-2\lambda^2 l^2)}{\sin x\,l\,h_\lambda^2},\quad
 \eta'=\frac{\lambda U\cos y}{l h_\lambda}.
$$
Use the preceding derivative of $A$ for $D'$ with the largest-order parameter held fixed, or $s_r=0$ in a grouped box. Evaluate $G$ at a midpoint of $U$ and add the derivative enclosure times the offset. The coefficient of $\beta_n$ in $c$ is $n/(n+1)$.

* In **coupled**, equal or overlapping individual optima may be given a zero charge. Otherwise both optima must fit strictly within both domains to use the improvement. Five interval intersections with (9) suffice for our test. The bound (10) uses a lower bound on $|t-z|$ by interval separation. The trivalent gain is capped by the other branch of (8), with negative lower bounds on $P$ replaced by zero because zero is a feasible angle. If $W_i\ge\mu$ cannot be certified for all three, no joint gain is used.

## 3. Linear inequalities

For each box the trial variables are the $\beta$ values of the smaller ungrouped orders. An unused second variable has zero coefficient. Every row has form $a x+b y+c>0$ with exact rational coefficients, using a lower bound on the constant term. A label stores a lower bound for $c_i-P_i(1)$ at zero potentials and the two coefficients of its dependence on the potentials. The original triple determines the linear form $B$. The stored variables **target** count the multiplicities in this form.

For the largest order (or grouped orders), the missing-cell row in (3) uses the lower order endpoint times a lower bound for $d_i-D$ after checking positivity. For grouped orders the same label encloses both choices of weight. Indeed $\lambda\ge n/(n+1)\ge(M-1)/M$ by concavity of sine. All grouped labels have zero gap at unit slope. Every trivalent multiset is tested except the original unmarked label multiset, handled algebraically in Section 6. All higher degrees use the two affine tests there.

Floating-point operations in **suggest** only nominate integer multiples of $10^{-8}$ for $\mu$. Choices may differ across machines. Every retained inequality uses interval tests with exact trial numbers, including the comparison $\mu^2 b<w^2$ for using (8). The largest certified lower bound over the trial slopes is valid because they share the same linear coefficients. **polygon** clips a rational square $[0,1/5]^2$ and proposes the average of remaining vertices. Acceptance requires that the point be nonnegative and every row strictly positive by direct rational substitution. Failing to find a point does not disprove any geometric statement.

## 4. Exhaustion of the order ranges

The lists **LOW**, **POOL** and **jobs** encode the following enumeration.

* For each $p=4,\ldots,12$ take $(p,N,N)$ from the first even $N>p$ with $1/p+2/N<1/2$ upward by twos. The starting values in order are $10,8,8,8,10,10,12,12,14$.
* For $p=8,10,12$ take $(p,p,N)$ with every integer $N\ge p+1$.
* For $p=4,6,8,10,12$ take even $q$ from $Q_p$ through $M_p-2$ inclusive, where $M_p$ in that order is $120,60,48,48,48$. Then take every even $N\ge q+2$. The five grouped boxes take both larger orders independently at least $M_p$.

A zero upper endpoint stands for an unbounded tail in order, including the limiting value $s=0$. A zero second order is the grouped case. Otherwise the variable largest order feeds both positions if these are equal. **run_family** subdivides failed boxes into consecutive subranges and explicitly checks first endpoint, adjacency and final unbounded tail. The grouped cases are required to pass without subdivision. Each of the 1,362 successful boxes certifies its whole range. The [secondary tests](review.md) include a different subdivision.
