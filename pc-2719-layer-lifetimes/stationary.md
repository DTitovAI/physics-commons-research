# What a collapsing switching rate would entail

Denis Titov · PC‑2719 · [Model, levels and energy hypotheses](decay.md)

There are several inequivalent experiments. Starting a clock when a typical visit to the low level begins is different from starting it at an arbitrary time during a long low episode. This section addresses the first convention, without assuming a renewal process or a two-state Markov fit. It works even for the exact axial drive, where the all-start build-up guarantee fails.

## 1. The stationary experiment

Take a two-sided stationary ergodic solution in the energy class with $\mathbb E V<\infty$. Assume $P_{\rm lo}G=0$, which holds for the high shells here. Let $q_c=\Pr(X(0)\ge c)$ and suppose $q_b>0$. In this section take zero dwell and the non-strict hitting convention. Use $C\ge1,\kappa>0$ such that
$$
 \Pr\{ X(s)>a\text{ for all }0\le s\le t\}\le C e^{-\kappa t} . \tag{12}
$$
These constants are height-uniform on $0<H\le H_*$ for the fixed experiment. Indeed stationarity and (2) give $\mathbb E V\le D$ by sending the elapsed time to infinity. By the quiet trial at a fixed terminal time from a ball of positive probability, $\Pr(X<a)>0$. By ergodicity both sets are visited in both directions indefinitely. For a stationary mixture one must first restrict to components that visit both sets.

Record one high arrival $U_j$ at the first hit of $b$ after reaching $a$, then one low arrival $D_j$ at the first subsequent hit of $a$, and so on. Recurrence and continuity define the alternating arrivals without a distinguished starting cycle. Large oscillations cannot accumulate in finite time. Both point processes have the same intensity $r$, the expected count per unit time. To see finiteness let $Z=\sqrt{2X}$. In the unforced low modes the projected equation is absolutely continuous and
$$
 |Z'|\le K(\sqrt V+V) \quad\text{a.e.}                            \tag{13}
$$
The viscosity term follows from the fixed eigenvalues. Moving the derivative in the quadratic term onto each smooth test mode gives the second term. The normalized horizontal basis has bounds independent of height. The norm of an absolutely continuous vector has variation bounded by its integrated speed, also through zero. Each complete rise uses variation $\sqrt{2b}-\sqrt{2a}>0$. At most one incomplete rise has to be allowed at the left endpoint. Thus the intensity is finite. Counts of the two types over a long interval differ by at most one, so their intensities agree. They are positive by recurrence.

Define $m_-$ as the crossing average of $D_j-U_j$ and $m_+$ as that of $U_{j+1}-D_j$. For example,
$$
 r m_-=\mathbb E\sum_{U_j\in[0,1)}(D_j-U_j).
$$
Use starts at $D_j$ for $m_+$. This is the mean per episode, with every episode counted once.

## 2. Bounds without independence

For every $t\ge0$,
$$
 \begin{split}
 r(m_-+m_+)&=1,\\
 q_b\ \le\ r m_-&\le rt+C e^{-\kappa t},\\
 r&\ge\frac{\kappa q_b}{2\log(2C/q_b)}.                       \tag{14}
 \end{split}
$$

For the first identity charge all instants of each half-open episode to its start. The expected total length charged to starts in $[0,1)$ equals the expected covered length in $[0,1)$. Indeed split lengths among integer unit intervals, shift each term by its integer displacement via stationarity and sum by Tonelli. Together the two types partition time. Instants at $X\ge b$ belong to high episodes up to a null set of endpoints. For a high episode, count the final $t$ units of length or the whole length, whichever is smaller. Their mean contribution is at most $rt$. Each remaining instant has no visit to $X\le a$ in the next $t$ units, so contributes in total at most (12). This proves the second line. Use $t=\kappa^{-1}\log(2C/q_b)$ in that line.

Consequently the mean build-up time **per low arrival** is finite whenever $q_b>0$ on the ergodic component. It stays bounded along any height sequence with $q_b$ bounded away from zero. If $r\to0$, choose $t=\kappa^{-1}\log(C/r)$ for small $r$, in fixed time units. Then
$$
 m_-\le1+\kappa^{-1}\log(C/r),\qquad
 m_+\sim r^{-1},\qquad q_b\to0.                                \tag{15}
$$
In particular, under the stated uniformity, divergence of $m_+$ is equivalent to $r\to0$ and forces vanishing high occupancy. Divergence of $m_-$ would force $r\to0$ as well, hence divergence of $m_+$, with $m_-/m_+\to0$. The bound for starts with uniformly bounded expected energy in the decay theorem is stronger. Such a bound on the energy **at high arrivals** is not silently assumed here.

## 3. A converse with threshold slack

For $a<c<b$, every complete crossing consumes at least $\sqrt{2b}-\sqrt{2c}$ variation in the region $X\ge c$. Apply (13) to $(Z-\sqrt{2c})_+$ on the disjoint rising episodes, divide by the observation length and pass to infinity in expectation. Thus
$$
 r(\sqrt{2b}-\sqrt{2c})\le K\mathbb E[(\sqrt V+V)\mathbf 1_{\{X\ge c\}}]
 \le K\big(2\mathbb E[V+V^2]\big)^{1/2}\sqrt{q_c}.              \tag{16}
$$
The last form requires a second moment of $V$. It is uniform for stationary Galerkin laws. Indeed the drift of $V^2$ is at most $-4\alpha V^2+6QV$. Apply stationary Itô to a smooth increasing concave truncation of $V^2$ whose derivative is one up to a growing radius and zero beyond twice that radius. Drop the nonpositive second derivative term, then use Fatou to obtain $4\alpha \mathbb E V^2\le6Q\mathbb E V$. The same bound passes to stationary limits by lower semicontinuity.

With this moment bound, if $q_c\to0$ even at one fixed lower threshold $c\in(a,b)$, the mean build-up time diverges. Vanishing $q_b$ alone is not asserted sufficient. Equations (14)–(16) give two tests in terms of the stationary energy distribution, without choosing a tail model for first-passage histograms. They do not determine whether the relevant turbulent stationary components persist or lose their high occupancy at any particular height. Nor do they prescribe the law of a randomly perturbed launch from zero.
