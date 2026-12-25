# Diverting an activated-random-walk edge to the sink

## 1. The comparison and its equality case

Let $V$ have $n$ vertices and let $\partial$ be absorbing. From each vertex there is a positive probability path to $\partial$ for the jump matrix $P$. Divert mass $a>0$ from $P(u,v)$ to $P(u,\partial)$ for $u,v\in V$, leaving the other transitions alone. Call the new matrix $Q$. One may divert all of $P(u,v)$ or just a part. Every vertex can still reach the sink. Take a finite positive sleep rate $\lambda$. Let $S_P,S_Q$ count sleepers at stabilization under these laws.

**Theorem.** For any deterministic finite initial configuration of active particles, at every integer $k$,
\[
                  \Pr(S_P\ge k)\ \ge\ \Pr(S_Q\ge k).
\]
Starting with one active particle at every vertex, there is equality in law exactly when $v$ cannot reach $u$ in $P$. If it can, the inequality is strict already at $k=n$. A path of length zero counts, so this includes $v=u$.

In particular this gives a positive answer for the full diversion in PC-10344. It implies stochastic superadditivity without a boundary correction: for a partition of $V$, divert all edges crossing between parts to the sink, one by one. The last count has the law of a sum of independent counts from the separate parts with these absorbing boundaries. No claim about the arrangement of the sleepers in the two systems is needed.

## 2. Stack facts, including a forced jump

Use an independent stack at each site, with sleep probability $s=\lambda/(1+\lambda)$, otherwise a jump drawn from the site's row. Topple any active site by consuming its next instruction. Sleep does nothing when there are at least two particles there. A jump removes one particle and delivers it at its destination, waking any sleeper there, or loses it at the sink. This includes a loop as removal and immediate return. Taking clocks of rate $1+\lambda$ per active particle and allowing ineffective sleeps gives the specified dynamics. Order independence allows other legal choices.

We use the usual acceptable-toppling version of least action (Rolla, Lemma 2.1 and Forien, Lemma 6). Here are the details to include loops, directed arcs and deterministic instructions. An acceptable toppling can also use a sleeping particle, waking it first. A legal toppling needs an active particle. A sleeping particle has mass one. In site-state order $0<\text{asleep}<1<2<\dots$, adding an active particle is monotone. It commutes with an already acceptable local removal or sleep, as checked at one sleeping or one active particle and immediately at larger counts. A self-jump is a removal followed by such an arrival. At one site put all incoming particles first, then execute the local removals and sleeps in stack order. This gives the same state for an acceptable history, also for self-arrivals. The local operations are monotone on their acceptable domain.

If a legal sequence would first exceed the toppling counts of an acceptable stabilizing sequence at $x$, just before that step it has used the same number there and at most as many elsewhere. The same local instructions at $x$ with at most as many arrivals cannot leave it active when the acceptable sequence left it stable. This proves least action. Applying it in both directions gives equality of legal final counts and states. Since sink jumps are counted by stack prefixes, a legal stabilization retains at least as many particles as an acceptable stabilization from the same start on the same stacks.

For either homogeneous law, any nonanticipating legal schedule stabilizes almost surely: prescribe next jumps down a chosen shortest-path tree to the sink. Each decreases the sum of distances by one. From a bounded total population this gives a uniform positive probability of stopping within a fixed number of steps. Repetition suffices. The same holds with finitely many special instructions at $u$ followed by ordinary $Q$ stacks. While a special instruction is pending, one can force distance-decreasing moves at other sites until stopping or toppling $u$, then repeat with one fewer special instruction. The bound at the other sites follows from the same potential. These arguments apply also to unused fresh suffixes.

One useful consequence: with an extra active particle at a site $x$ that is empty or active in the background, force it through consecutive sleep instructions up to and including its first jump. These are acceptable topplings. They leave the background at $x$ unchanged before delivery of the jump, whether it originally held zero or several active particles. With ordinary fresh stacks the destination has the site's jump law and all remaining stacks are fresh. This would fail for a sleeping background at $x$.

## 3. One marked instruction

Fix $k$ and $j\ge1$. The first $j-1$ instructions at $u$ are ordinary $P$ instructions. Force instruction $j$ there to be a jump to $y\in V\cup\{\partial\}$. All subsequent instructions are ordinary $Q$ instructions. At sites other than $u$, the common law applies throughout. Let $H(y)$ be the probability of at least $k$ final sleepers, including histories in which the marked instruction is never used.

We claim
\[
                     H(x)\ \ge\ \sum_y Q(x,y)H(y)
                     \qquad (x\in V).                         \tag{1}
\]
For the inequality at a given $x$, choose a legal schedule that postpones $x$ whenever some other site is active. Run to stabilization or to and including the mark, initially sending that jump to the sink. The schedule does not inspect unused instructions. Before the mark, if $x$ ever actually falls asleep, it was the only active site and stabilization has ended. No initial particle was sleeping. Thus on reaching the mark, $x$ is empty or active after the sink jump. When $x=u$ the jump itself leaves zero or some number of active particles there.

Fix a reached prehistory including this sink jump and call its resulting configuration $\eta$. Conditional on it, all unused instructions are fresh $Q$ instructions: the mark is spent and at the other sites $P$ and $Q$ agree. This follows by conditioning on each finite revealed history. Replacing the destination by $x$ gives exactly $\eta$ plus an active particle at $x$, with the same suffix law. Force that particle through **one** jump by the procedure in Section 2, then stabilize legally. By least action the legal tail from the extra particle at $x$ is at least the tail of this acceptable procedure. The latter tail is the $Q(x,\cdot)$ average of legal tails from $\eta$ plus a particle at $y$, with no addition for the sink. Each is the continuation for original marked destination $y$. For a loop, delivery returns the particle to $x$.

On histories that miss the mark every destination gives the same outcome. Integration gives (1). Crucially, for each fixed $x$ the same prehistory schedule is used for *all* $y$ on the right. Then $x$ can change. Order independence for each fixed destination ensures that the vector $H$ in all these comparisons is the same unconditioned vector. We never require a schedule keeping every site free from sleepers.

Iterate (1) with the absorbing row at $\partial$. Since $Q$ is absorbed almost surely, boundedness yields $H(x)\ge H(\partial)$ for every $x$.

## 4. Restoring the full row law

Let $T_j$ be the sleeper tail with the first $j$ instructions at $u$ sampled with $P$, and all later ones with $Q$. At all other sites the laws agree. For $j\ge1$ the only difference from $T_{j-1}$ is the mark of Section 3, hence
\[
             T_j-T_{j-1}=(1-s)a\,\big(H(v)-H(\partial)\big)\ge0 .
\]
Here $j$ indexes individual instructions, including all sleep attempts. We have $T_0=\Pr(S_Q\ge k)$. Couple the prefixes with one infinite $P$ array. Almost surely its legal stabilization reads finitely many instructions, so for all large $j$ the hybrid agrees through the end of the same stabilization. Thus $T_j\to\Pr(S_P\ge k)$.

## 5. When does the law actually change?

Assume full one-per-site active start. First let $v$ reach $u$. A path stopped at its first visit to $u$ is unchanged by diversion. Write $h$ for the probability from $v$ of hitting $u$ before absorption under $Q$, with $h=1$ at $v=u$. Use $j=1,k=n$ in (1). For $x=u$, process all other vertices first whenever possible. With probability $s^{n-1}$ they each sleep on their first instruction. After the marked jump to the sink, $u$ is empty. With destination $u$ the extra particle sleeps on its next instruction with probability $s$. If its first subsequent jump goes to the sink (probability $Q(u,\partial)>0$), the forced procedure loses that particle and legal stabilization keeps all $n$. On every other realization least action still gives the weak comparison. Consequently
\[
 H(u)-(QH)(u)\ \ge\ s^n Q(u,\partial).
\]
Since $H\ge H(\partial)$ everywhere, stopping the bounded supermartingale $H(X_t)$ for a $Q$-chain at $u$ or the sink gives $H(v)-H(\partial)\ge h s^n Q(u,\partial)$. The first interpolation step alone proves
\[
      \Pr(S_P=n)-\Pr(S_Q=n)\ \ge\ (1-s)a\, h\,s^n Q(u,\partial)>0 .
\]

Now let $v$ fail to reach $u$. Let $B$ consist of $v$ and every nonsink vertex reachable from it. There is no jump from $B$ back to its complement in $V$, and $u$ is outside $B$. Stabilize the complement first, holding $B$ frozen. Couple the two laws there by sending the diverted jumps to the sink instead of to $v$. This leaves the same exterior outcome. Inside $B$, each site still has its original active particle, possibly with extra arrivals. Move only particles above one per site until no extras remain. These moves are legal, as sleep attempts while processing extras do nothing. A routed extra leaves through the sink almost surely. For example, follow it from site to site until exit before processing the next extra. This leaves one active particle everywhere in $B$ and fresh stacks, conditionally on any exterior history. The interior final law is therefore common and independent of that history. This proves equality in law, completing the characterization.

The restriction to all-active starts in the main comparison matters. For example, start with a lone active particle at $u$ and a sleeper at $v$, take $P(u,v)=P(v,\partial)=1$, and divert the first edge completely. With diversion at least one survives for sure. Without it, both can be lost.

## References and scope

- [Physics Commons PC-10344](https://openrsi.foundation/openrsi-physics/commons/p/PC-010344/) asks for the comparison for a full active start and one diverted edge.
- [N. Forien, arXiv:2502.02579v2](https://arxiv.org/abs/2502.02579v2), Sections 2.4, 2.5 and 3. The directed-edge question is in Section 2.5. The stack interpolation and priority idea come from his proof on the line. Here priority depends on the trial destination. One forced jump and the absorbing-chain maximum principle replace separation into left and right regions.
- [L. T. Rolla, arXiv:1906.05037](https://arxiv.org/abs/1906.05037), Section 2, especially Lemma 2.1, for the stack and least-action method.

These are finite-graph count results. They give no general density-conjecture or spatial correlation theorem.
