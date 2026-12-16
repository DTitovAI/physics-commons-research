# A unitary upper bound with constant overhead in the leading order

This is an adaptation of [Bo Chen's protocol, issue 995](https://github.com/bochencs/pc2715-thermal-powerlaw-qst/blob/8b8ca7d574d7f4e6e24e8d1ddc5e47ba3e525501/main.tex). The cooling sweep, calibrated sign pulses and recursive encoding are due to that work. The refinement here is to make the untouched bank a constant fraction of a cell and sum two different geometric costs separately. It is useful because the setup and routing costs have strict power slack. All logarithms without subscript are natural.

## 1. Supply of clean controls

An adjacent two-qubit unitary uses bounded time by a Hermitian logarithm. Fixed-size gates can be synthesized on neighbours, for example a Toffoli uses controlled square roots and CNOTs by the identity $a+b-(a\oplus b)=2ab$ on bits. Take $n=\lceil100/u\rceil$ bath qubits and an additional thermal pivot. In the computational basis let the original signs be $z$ for the pivot and total $M$ for the other spins. Flip those spins controlled on pivot bit one, so their sum is $zM$. Rotate the pivot about $Y$ by angle $\pi/2-\pi zM/(2n\delta)$, adding the contributions from the now available signs by controlled rotations. The two sweeps take $O(n)$ time by exchanging the pivot successively with neighbours and restoring positions. For either initial pivot sign its error probability is

$$
 \sin^2\!\left(\frac{\pi(M-n\delta)}{4n\delta}\right)
$$

and its average is at most $\pi^2/(16nu)<1/12$ by the variance of $M$.

From disjoint groups combine triples of pivots by the permutation interchanging $100$ and $011$, taking the first bit as output. This implements majority on that bit. The diagonals transform by permutation, and different branches begin independently, so the new error is at most three times the previous squared error, even in the presence of coherences within a branch. Use
$h=\lceil\log_2(20\log L)\rceil$ levels. One register bit costs $m=(n+1)3^h$ sites and $O(m)$ time by parallel routing inside disjoint intervals at each level. Its error is at most $4^{-2^h}/3$. In analysis, replace the joint state by its normalized projection onto all register outputs zero. Its trace distance is at most $\sqrt{L4^{-2^h}/3}$ by projecting a purification. Those outputs then factor from the discarded workspace. The replacement bounds half-diamond error by the same number since the input and any reference start independent of the bath. No measurement or actual projection is used.

## 2. Size and calibration

Choose an integer $a\ge3$ with $a^{\alpha-2}>3$. Take $K=\lceil200\log_2 L\rceil$ work bits and a seed per cell. Use

$$
 B=\max\{(K+1)m,\lceil160u^{-1}\log L\rceil\},\qquad
 b=2B+1 .
$$

Take the largest power $N=a^d\le L/b$. This tends to infinity. Divide the chain into $N$ nearly equal cells of lengths between $b$ and $(a+1)b$. There is room for the $K+1$ preparation blocks, a **separate** bank of $B$ untouched thermal spins and the unknown qubit where needed. Only the first cell uses the unknown qubit as its seed, omitting its seed cooling. Permutations to route registers or the final seed within a cell take $O(b)$ parallel depth, e.g. by odd-even transposition on predetermined wire labels. Here $b=O(L^\gamma\operatorname{polylog} L)$ and $b/B\le 3$.

Condition for analysis on the initial classical bank words. With probability at least $1-2L^{-19}$, every bank sum $M_i$ lies between $s=B\delta/2$ and $3s$ by Hoeffding and a union bound. Put $p=\lceil12\log_2 L\rceil$. For each bank, reversibly write signs $\xi_{ij}=\pm1$ on work bits such that
$$
 f_i=\sum_{j=1}^p2^{-j}\xi_{ij},\qquad
 |f_i-s/M_i|\le 2^{-p}
$$
on good words. The grid consists of midpoints partitioning $[-1,1]$ into $2^p$ equal parts. Use a fixed default on bad words. A lookup over the $B+1$ possible counts of ones suffices. Sweep a register through the bank, conditionally incrementing a binary counter from high bit to low, then use equality-controlled XORs for that lookup and undo the counting. For an increment toggle each bit if all lower bits and the bank control are one. A chain of Toffolis with reverse uncomputation uses at most the control count in clean scratch. The digit bits, counter of $\lceil\log_2(B+1)\rceil$ bits and scratch fit in $K$ for large $L$. With adjacent routing inside a register and past each bank spin the time is $O(b\operatorname{polylog}L)$. All real approximations in the table can use a fixed nearest midpoint, or an extra bit and rounding to within the displayed accuracy.

## 3. Interactions and transfer

For disjoint groups $P,Q$ of cells in physical span at most $R$, the target pulse on seeds is generated for duration $T$ by
$$
 s^2 R^{-\alpha}\sum_{i\in P,k\in Q} Z_i Z_k.
$$
For digit pair $j,l$ coherently complement each bank according to the XOR of its seed bit and the negative-sign bit for digit $j$ on side $P$ or $l$ on side $Q$. Turn on all intergroup bank $ZZ$ interactions of strength $R^{-\alpha}$ for time $T2^{-j-l}$ and undo the complements. The pair constraint holds and these durations sum to at most $T$. The bank sum on the transformed word is $M_i\xi_{ij} Z_i$ on the seed. After all pairs of digits the integrated generator has $M_i f_i M_k f_k$ in place of $s^2$ for each pair, and the banks and sign registers are restored. All the induced generators commute. On good words the relative error of each coefficient is at most $9\cdot2^{-p}$. Taking
$$
 T=\frac{\pi R^\alpha}{4s^2 |P||Q|}
$$
therefore gives operator error at most $(9\pi/4)2^{-p}$ on the full seed space, also for the inverse with reversed interactions. Each round of complements uses parallel local sweeps. Extra local time per pulse is $O(b\operatorname{polylog}L)$.

Within a repetition code every seed $Z$ is a logical $Z$. Thus the ideal pulse followed by the two logical phases $e^{i\pi Z/4}$ acts as controlled-Z up to global phase. To encode on $v=a^k$ consecutive cells from either endpoint, divide into $a$ children. Put the other child roots in the plus state. Encode all children recursively in parallel. Couple the root child by logical controlled-Z to each other child. For root bit $x$ the target children now encode $(|0\rangle+(-1)^x|1\rangle)/\sqrt2$. Decode these targets in parallel, Hadamard their roots and re-encode. This gives the desired encoder also for coherent inputs. The base case on one cell is identity. Apply the left-root encoder and inverse right-root encoder on the same cells, then route to the last site. Thus no clean ancilla from outside the chain is needed.

## 4. Cost

At most $v^2$ pulses are needed for an encoder by induction using the child multiplier $3a-2$ and $a-1$ extra pulses. Operator errors telescope, so the error of both encoders on good words is $O(N^2 2^{-p})$. The bound holds for arbitrary input-reference states by purification. Adding the bad-word probability and the replacement cost from Section 1 gives half-diamond error $o(1)$.

Take $R=(a+1)bv$. The time $F(v)$, with $F(1)=0$, obeys
$$
 F(v)\le3 F(v/a)+C_a\left(b\operatorname{polylog} L+
 u^{-1} b^{\alpha-2} v^{\alpha-2}\right)
$$
since each group has $v/a$ cells and $b/B$ is bounded. With $\eta=\log_a3<\alpha-2$, summation bounds the local part by $O(N^\eta b\operatorname{polylog}L)$, including preparation and routing. This is $o(u^{-1} L^{\alpha-2})$ since $N\le L$ and $bu$ is polylogarithmic. The pulse-duration part sums with ratio $3/a^{\alpha-2}<1$ to $O(u^{-1}(bN)^{\alpha-2})$. This proves the constant-factor bound.
