# PC-9801 · internal attempts to falsify the extension

## Scope and competing results

[Chen, (7.1)](https://arxiv.org/pdf/2107.04777) and [the card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009801/) ask about the absolute integral over finitely many descending simple zeros. [Sun, Theorem 8.1](https://hexagonmath.org/pdf/2612.01647v1) already treats alternating weak signs for smooth data. The additional scope of the [proof](proof.md) is $C^\alpha$ transport, any real mean, arbitrary zero set, exclusion of isolated strict upward crossings, and one fixed retained label with a specified whole-interval lower bound. The smooth case alone would supply no basis here for a novelty claim. A [prior smooth argument](https://itsdavis.com/solved-conjectures/results/de-gregorio-circle/proof/) already selects a fixed zero and gives a terminal estimate. The coefficient two at zero mean also follows directly from the known differential inequality once such a label has been found. We do not claim a new pressure formula.

## Independent route to the first terminal label

To check the diagonal argument in §3, take the same sequence with $y(t_j,a_j)\to0$ and $a_j\to a$. The inverse-cube estimate forces $\omega_0(a)=0$. Convexity of $Y$ passes through the limit on compact intervals. Denote the terminal rescaled time by $S=\sigma(T)<\infty$. For every $0\le x<S$, the chords from zero to $\sigma(t_j)$ give
$$
Y(x,a)\le (1-x/S)Y(0,a).
$$
Indeed the other endpoint tends to zero and the label convergence is used only at fixed interior times. Thus $y(t,a)\to0$ and $\int_s^t q_a$ diverges to positive infinity. This again supplies arbitrarily large positive readings, now on a single zero. Applying (3.1) backward gives the same threshold. The second selection in §4 is still needed to eliminate a possible upward crossing.

## Signs and boundary cases

* The pressure correction for the constant mode has sign plus. On a constant solution both the strain and pressure vanish. Dropping $m^2$ would contradict this. The [coefficient check](check.py) also tests mixed modes and both signs of the mean.
* For $w(x)=\sin x$, $Hw=-\cos x$, and the largest reading is at $\pi$, a downward crossing. With finitely many simple zeros the winding argument proves the stronger count that above every regular threshold the number of descending zeros dominates that of ascending ones. [Chord tests](crosscheck.py) compare the sorted lists using rational arithmetic and include simultaneous clustering. The theorem for arbitrary sets needs only the maximum.
* The sine test would also reveal use of the opposite analytic half-plane. Touching zeros and zero intervals are retained. No differentiability of the boundary curve, no ordering of infinitely many crossings, and no time-uniform separation of zeros is required.
* An empty zero set contradicts (3.2) at a finite breakdown. The identically zero datum causes no difficulty. The cotangent comparison uses only the first branch. For zero mean it is essential to pass to the limit in the cotangent **bound**, since the angle itself loses magnitude information.
* Strong time continuity in the top Hölder norm is not used. Compactness gives lower exponents and the upper Hölder bound survives. The limiting strain is continuous along trajectories, even when the pointwise pressure series is not available. Choosing the exponent below one is essential to the stated local theory.

[Output](checks.txt) records finite consistency checks. The Riccati equality checks use floating point. The integer and dyadic coefficient comparisons and rational winding tests are exact. The continuation and compactness arguments are analytic. There is no independent expert verdict here.
