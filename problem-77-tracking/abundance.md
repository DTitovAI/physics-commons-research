# Exponentially many choices under a prescribed constraint

The following two extensions quantify the freedom left by the [tracking and winding construction](proof.md). They use the identity blocks in the [entropy proof](entropy.md). They concern existence and orbit counts.

## Tracking an entire route

Fix $0\le r<1/T$. There are $C<\infty$ and $\epsilon>0$, uniform in the target path, with the following property. For every two-sided path $z$ of maximum-norm Lipschitz constant at most $r$, let $S_z$ be the initial points in the lift satisfying $|X(t)-z(t)|_\infty\le C$ for every real $t$. Let $s_n$ count the maximum size of a set in $S_z$ whose elements are pairwise separated by $\epsilon$ on the torus at some integer time between 0 and $n$, which may vary with the pair. Then
$$
 \liminf_{n\to\infty} n^{-1}\log s_n > 0.0134(1-rT).                 \tag{A}
$$
No invariance property is required of $S_z$.

Fix a family of $M$ identity blocks of equal letter length and cost at most $D_*$ with $\log M / D_*>0.0134$, obtained by fixing the large index in the entropy proof. All blocks have exactly zero translation in the lift. In every route step insert $m$ independently chosen identity blocks before the usual eight-direction circuit with $N$ loops. Use
$$
 N=\left\lceil\frac{r mD_*+137}{1-rT}\right\rceil.
$$
Start a step at a chart center with error at most 120 at a representative start time $s$. Choose a completion of the word to define a representative time $s'$ just after the $m$ identity blocks. This represents the same chart center and $s'-s\le mD_*+0.02$ by (2). Round the required displacement to $z(s'+NT)$ as in Section 5. The absolute coordinate before rounding, after subtracting the fixed translation of magnitude 13, is bounded by $120+13+r(mD_*+0.02+NT)<N$. Every extension gives terminal error at most $1+r(1650.02)<120$ by (2). At a later step we may take its start time from the chosen extension. The step lasts at most
$$
 P_m=mD_*+NT+1650 .
$$
The error between marks is bounded by $C=122+(1/\pi+r)P_m$, including the change of representative arrival times. This constructs every forward word from the same initial center by fixed choices of completions and tie rules.

To extend backward from that center one may use ordinary circuits only, with this same $N$. Construct backward by aiming $NT$ earlier, subtracting rather than adding the forward circuit displacement. The inverse feasible translations have the same sign-sum cube and opposite fixed offset, so the same rounding and time bounds hold. Each inverse step means placing a forward circuit to the left in the bi-infinite word. Formula (2) applies to the duration of a common suffix ending at time zero just as to a common prefix. The constructed past can be kept fixed while changing the forward choices. The chart center at time zero is an integer translate chosen once. Actual chart positions differ from their centers by less than a turn.

Two sets of forward choices that first differ within the first $j$ route steps separate by time $jP_m$ by the disjoint departure argument. Identity blocks have equal letter length. The intervening circuits also have fixed letter length $N+8$. The codes can therefore be parsed at these positions even if a rounding tie occurs. This gives $s_n\ge M^{m\lfloor n/P_m\rfloor}$. As $m\to\infty$, $m\log M/P_m\to(1-rT)\log M/D_*$. Fix one sufficiently large finite $m$ to get the strict bound (A).

## Periodic realizations

For a vector $k\in\mathbb Z^3$ and time budget $t\ge T |k|_\infty+5500$ put
$$
 j=\left\lfloor\frac{t-T|k|_\infty-5500}{D_*}\right\rfloor .
$$
Prepend any $j$ identity blocks to one fixed winding word of Section 4. Repeating the result gives $M^j$ marked periodic points at different initial positions on the torus, by separation, each with a period at most $t$ realizing $k$. On a single periodic geometric orbit, successive visits to the initial square are separated by more than $0.02$ units of time by base transversality. Even using nonprimitive periods, a geometric orbit accounts for at most $1+50t$ such initial points. There are at least $M^j/(1+50t)$ distinct geometric orbits on the torus with the required winding over some period within the budget. In particular the count grows exponentially for each fixed winding, including zero.
