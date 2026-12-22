# Cyclic reduction and the numbered periodic colored Fredkin chain

## 1. Statement

Use the ring in [PC-90609](https://openrsi.foundation/openrsi-physics/commons/p/PC-090609/) with sites numbered $0,\ldots,N-1$ clockwise. The letters are $u_a,d_a$, $1\le a\le s$. A peak $P_a=u_a d_a$ may pass any single letter in either direction and may be recolored. A mismatched adjacency $u_a d_b$, $a\ne b$, marks the vertex. Nothing is removed from the move graph.

Put
$$
A_q(t)=\frac{1}{t}\sum_{d\mid t}\varphi(d)q^{t/d}
\qquad (t\ge1)
$$
where $\varphi$ is Euler's totient. **Theorem.** For all $N\ge3$, $s\ge2$, the following is the dimension of the zero-energy space.
$$
D_s(N)=2s^N+
\begin{cases}
2\displaystyle\sum_{j=0}^{(N-3)/2} A_s(2j+1),&N\ \text{odd},\\[3pt]
2+2\displaystyle\sum_{j=1}^{N/2-1} A_{s^2}(j),&N\ \text{even}.
\end{cases}
$$
Here is a complete label, including for the components that contribute zero to this dimension.

In a working copy delete adjacent matched peaks cyclically until none remains. Retain the original site index of each surviving letter. Write $m$ for the final length and $p=(N-m)/2$. Use disjoint label types.

* **Frozen**, $p=0$. Keep the entire numbered word.
* **Mobile with core**, $p>0$, $m>0$. Keep the clockwise cyclic word of surviving letters, with each letter decorated by its site parity if $N$ is even. Take up to rotation, with decorations attached. Do not identify reflections.
* **Empty**, $m=0$. Keep the original site parity of the up letter in the last peak deleted.

A label survives precisely when it is empty or its remaining letters all point the same way. For the frozen type the remaining letters are the whole word. The algorithm uses no orbit search. Even repeated scans for a peak and for a lexicographically least rotation take only quadratic time.

## 2. Independence and invariance

At any stage two different deletable peaks are disjoint, since a shared endpoint would have to be both up and down. Each can still be removed after the other. For a nonempty terminal word, induction on length by commuting any two possible first deletions therefore gives the very same surviving indexed circle. The same argument determines whether the result is empty. A two-letter circle has at most one directed peak.

On an even ring the original site parities alternate through every nonempty stage, since every deletion removes two consecutive letters. In an empty reduction, commuting two deletions could affect the last up parity only if they exhaust the circle. In that case there were four letters and the two disjoint peaks began at sites of the same parity. Induction now gives the claimed well-defined bit even for an empty reduction.

For either elementary move delete the moving or recolored peak first on both sides. The residual cyclic letter order agrees. In a hop the bypassed letter moved by two sites, so all remaining parities agree for even $N$, including moves through the numbering cut. As $N\ge3$, the first deletion cannot exhaust the circle. Thus even in the empty case the rest of a common reduction gives the same bit. Frozen words admit no moves. This proves invariance.

## 3. Realization by actual moves

Deletion is only a label computation. To implement a reduction without ever shortening the physical word, distinguish active letters from two-letter blocks. Initially all letters are active. Maintain the cyclic order of active letters and, for even $N$, their original parities. Every inactive block is a matched peak. If two consecutive active letters form the next peak to delete, slide each intervening block past the left endpoint, starting with the nearest. That endpoint moves two steps per block. The two active letters are now physically adjacent and may be treated as one more block. This argument works across the cut and for the final pair. Recolor blocks as needed.

In the empty case this leaves a tiling by matched peaks. Recoloring all of them to color 1 gives one of two numbered alternating words. Its up parity is exactly the bit of the last pair, since all peaks now start on the same parity.

Otherwise choose a first surviving letter. Gather the blocks in the gap before it, sliding blocks from other gaps past single surviving letters. For example, traverse the surviving letters from the chosen one clockwise, pushing all blocks in each following gap past the next letter, until reaching the final gap. Recolor all blocks to 1. The core now occupies consecutive sites. If $p>0$, passing the first block after the core backwards across the entire core shifts the core start by two sites and leaves all blocks together. Repeating realizes every start for odd $N$ and precisely all starts of the right parity for even $N$.

Two words with identical mobile labels admit corresponding choices of the first surviving letter. They therefore reach the same packed numbered representative. The empty case was handled above and equality of frozen labels is literal equality. All moves are reversible, proving completeness. In particular we have never granted free translation of the numbered ring.

## 4. Marks and enumeration

An adjacent mismatch in a word survives every deletion in its reduction. Neither letter can be the first of the two removed, since its only possible partner for deletion is the other. Thus every marked vertex has a mixed terminal word. Conversely, a cyclic terminal word with both directions contains an up followed by a down, and the colors must differ by irreducibility. If there are blocks, choose the start of the packed representative so this adjacency is internal to the core, for instance starting with that up. This realizes a mark. The same adjacency already exists in a frozen mixed word. Hence the rule tests the entire component, including unmarked vertices connected to marks.

The edge projectors force equality of amplitudes along each edge and the diagonal projectors force zero amplitude at each mark. Positivity identifies the kernel with the common kernel. Each surviving component supplies exactly one independent vector, constant on that component and zero elsewhere.

There are $2s^N$ surviving frozen words. Empty reductions contribute two for even $N$ and none for odd $N$. At each remaining $m=N-2p>0$, $p\ge1$, choose one of the two directions. For odd $N$ the label is an ordinary necklace of $m$ colors. For even $N$ start at an even site and read ordered pairs of colors at consecutive even and odd positions of the packed core. The possible changes of starting even site rotate these $m/2$ ordered pairs. This gives a necklace on $s^2$ symbols. Every label counted this way is realized just by appending $p$ color-1 peaks to its pure core. Averaging the fixed words of each rotation gives $t^{-1}\sum_{h=0}^{t-1}q^{\gcd(t,h)}=A_q(t)$. Summing yields the formula.

## 5. Scope and checks

[Srinivasan, Kundu and Balram, §IV](https://arxiv.org/pdf/2612.18751v1#page=13) raise the colored periodic Fredkin classification after their Motzkin analysis. We use precisely the two ring moves and penalties in PC-90609, based on [Movassagh, Eq. (8)](https://arxiv.org/pdf/1609.09160v2#page=16). The result makes no identification with variants having different color moves. For $s=1$ it gives $N+1$ for odd $N$ and $N+2$ for even $N$, in agreement with [Pronko, Theorem 1](https://arxiv.org/pdf/2507.18291v2#page=5). See also [Salberger and Korepin, §2.4.1](https://arxiv.org/pdf/1605.03842v1) for the uncolored periodic setting.

For $s=2$ the first four values, beginning at $N=3$, are $20,42,76,158$. The accompanying graph test checks both directions of the classification and the mark rule on small rings. The proof above covers arbitrary sizes.

## 6. Additional check by counting all components

The labels also count all components before imposing the marks. Let $B$ be the $2s$-by-$2s$ zero-one matrix with all entries 1 except for the $s$ entries from $u_a$ to $d_a$, which are 0. Set $R_h=\operatorname{tr}(B^h)$. This is the number of numbered peak-free cyclic words of length $h$, since closing the walk tests the wraparound adjacency too. For positive $m<N$ of the same parity as $N$ set
$$
S_m=\{0,g,2g,\ldots,m-g\},\qquad g=\gcd(2,N).
$$
Then the total number of components is
$$
R_N+2\,\mathbf 1_{\{2\mid N\}}+
\sum_{\substack{0<m<N\\ m\equiv N\pmod 2}}
\frac{1}{|S_m|}\sum_{t\in S_m} R_{\gcd(m,t)}.
$$
Indeed a mobile core is any peak-free cyclic word, since we may place the blocks in one gap. On even rings start at an even surviving site, so the rotations available when reading the label are the even shifts. For shift $t$ the fixed indexed cores are repetitions of a peak-free cyclic word of length $\gcd(m,t)$. This gives the formula by orbit counting. Subtracting $D_s(N)$ counts the components killed by a mark.
