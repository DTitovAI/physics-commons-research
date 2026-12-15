# A cyclic split gives a genuine holographic entropy facet at every even size from six

Denis Titov · Independent researcher

## 1. Statement

We work in the static Ryu–Takayanagi entropy cone as defined by graph cuts. The number $N$ excludes the purifier. Write $S(W)$ for the minimum cut of the terminal split with shore $W$.

**Theorem.** For each integer $k\ge2$ put $m=2k+1$, $N=m+1$. Take $G=\{0,\ldots,2k\}$ in cyclic order, one additional party $Z=2k+1$, and the purifier $O$. Use the following blocks, writing a letter for its singleton when appropriate and juxtaposition for disjoint union.

$$
D=[0,k-1],\quad X=k,\quad V=[k+1,2k-1],\quad Y=2k .
$$

All intervals here are inclusive. Let $I(i,j)$ be the $j$ consecutive points starting at $i$ on the cycle of length **$m$**. The following inequality is a genuine facet, for every such $k$.

$$
\begin{aligned}
&\sum_{i=1}^{2k-1} S(I(i,k+1)) + S(DXY)+S(DXZ)+S(DYZ)\\
&\quad\ge\sum_{i=1}^{2k} S(I(i,k)) + S(G)+S(DZ)+S(DXYZ).
\end{aligned} \tag{1}
$$

In particular this includes $N=6,8,10,12,14$ as required by [OpenPhysics-Bench 76](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-even-family). The unrestricted statement follows from one finite contraction below, a run-parity argument and [the rank criterion](criterion.md). It does not require extrapolating ranks or discovering new maps as $N$ grows.

## 2. Derivation and balance

Start with the odd cyclic expression of [Bao et al.](https://arxiv.org/abs/1505.07839) on $G$, including $S(G)$ on the right. Add the alternating expression

$$
\sum_{U\subseteq\{X,Y,Z\}}(-1)^{|U|} S(D\cup U).
$$

This is a conditional tripartite term, cf. [Hubeny and Liu](https://arxiv.org/abs/2609.22504v2). We make no sign assumption about it. Cancel $D,DX,DY$ to obtain (1). No terms remain common to the two sides. The left has $N$ terms and the right $N+1$.

Every pair vector is an equality. In the cyclic expression, two terminals in $G$ separated by the shorter cyclic distance $j\le k$ are separated by exactly $2j$ windows of either length. For just one terminal in $G$, the difference in the numbers of windows containing it is 1, canceled by $S(G)$. For neither in $G$ the value is zero. In the alternating sum a pair's separation depends on at most two of the three membership bits, so the third bit cancels it.

## 3. Reorder the columns

For terminal incidence words write bits in reading order. Put $s=k-1$. The left path of length $2s$ consists of pairs of columns

$$
P_{2i-1}=[k+i,2k]\cup[0,i-1],\qquad
P_{2i}=[i,k+i],\qquad 1\le i\le s.
$$

The corresponding right path columns are $G\setminus P_j$. The left suffix is $(XVY,DXY,DXZ,DYZ)$ and the right suffix is $(VY,XV,G,DZ,DXYZ)$. These are permutations of the columns of (1). In particular the omitted path complements are the two exterior $k$-windows and the term $D$ already canceled.

| Terminal | Left path | Left suffix | Right path | Right suffix |
|---|---|---|---|---|
| $a\in D$ | $(01)^a(10)^{s-a}$ | 0111 | bitwise complement | 00111 |
| $X$ | $(01)^s$ | 1110 | bitwise complement | 01101 |
| $k+j\in V$, $1\le j\le s$ | $(10)^{j-1}11(01)^{s-j}$ | 1000 | bitwise complement | 11100 |
| $Y$ | $(10)^s$ | 1101 | bitwise complement | 10101 |
| $Z$ | $0^{2s}$ | 0011 | $0^{2s}$ | 00011 |
| $O$ | $0^{2s}$ | 0000 | $0^{2s}$ | 00000 |

The suffix separates the six types. The positions of the double ones or the alternating endpoints distinguish the words within each type. Thus no two terminals are inseparable.

## 4. One fixed finite map

For an input path that contains a one, take $a,b$ to be the parities of the initial and final zero runs, respectively. Use the six bits $a,b,u_0,u_1,u_2,u_3$, with $u$ the left suffix. When the path is all zeros, use only the four suffix bits in a separate set of states. Index from zero, **first bit least significant**, with offset 64 for the separate set. The following 80 entries are the complete table. In the output integer the low two bits are the two endpoint marks, and the next five bits are the right suffix.

~~~text
24 16 16 17 28 24 20 16 88 80 80 81 92 88 84 80
88 80 80 81 92 88 84 80 80 81 82 83 88 89 80 81
16 80 80 81 20 16 84 80 80 81 82 83 84 80 86 82
80 112 112 113 84 80 80 81 112 113 114 115 80 81 82 83
0 16 16 80 64 80 80 88 64 80 80 84 96 112 112 80
~~~

Two finite facts suffice. They can be checked by [check_box in uniform.py](uniform.py) or directly.

* Compare entries at each single-bit change inside each set. Also compare each four-bit state $u$ to both states $(0,1,u)$ and $(1,0,u)$. The XOR has at most one set bit in each of $192+32+32=256$ comparisons.
* The required entries, in the same low-bit-first convention, are as follows.

~~~text
001000   0011100
010111   0100111
100111   1000111
110111   1100111
101110   1001101
011101   0110101
  0000   0000000
  0011   0000011
~~~

Place the two output marks at the first and last positions of the right path. For each **internal** run of zeros of odd length between two ones of the input, mark its first position. No other positions receive a one. In particular the all-zero case has no internal marks. Terminal words with nonempty paths have isolated zeros. Their endpoint parities are $01,10,11$ for the $D$ rows, $10$ for $X$, $00$ for the $V$ rows, and $01$ for $Y$. Thus the finite entries and internal marks give exactly Section 3. This includes $s=1$, where there is no interior position.

## 5. Why one change costs at most one

Only one edge of the input cube needs to be considered at a time. A suffix change follows a table edge. For a path change, orient it as an insertion of a one.

* Inside an internal run, let $l,r$ be the numbers of zeros remaining to the left and right of the insertion. The old length was $l+1+r$. If both are even, the old mark disappears. If both are odd, the old mark stays and one appears on the right. With parities different there was no mark and exactly one appears. Endpoint states do not change.
* Inside a prefix or suffix, let $l$ be the new exterior length and $r$ the new internal length. If $r$ is odd, the exterior parity stays the same and just one internal mark appears. If $r$ is even, no internal mark appears and the appropriate endpoint input bit flips. The table then changes by at most one bit.
* From the all-zero path the first insertion leaves two exterior lengths summing to $2s-1$, so their parities differ. This is precisely a link between the two sets of table states.

Thus the map contracts Hamming distance. To recall the proof of validity, assign every graph vertex its membership bits for a choice of minimum cuts on the left. The image words define feasible cuts on the right by the terminal check. Sum the edgewise contraction with graph weights. Minimizing the right cuts separately can only decrease their cost. This proves (1) on every graph and by closure on the entire static cone.

## 6. Rank and scope

Section 2, the coefficient sum $-1$, and validity meet all hypotheses of the [star criterion](criterion.md). Hence the equality space has dimension $2^N-2$, even when tested by the indicated graphs modulo two. Genuineness was checked in Section 3. This proves the theorem for all $k\ge2$.

The question about a uniform even generator was posed by the benchmark authors. The [odd cyclic, toric and projective-plane families](https://arxiv.org/abs/2401.13029) are relevant precedents. The proof gives one explicit family for even $N$. It neither classifies all facets nor addresses time-dependent generalizations. Priority relative to other recent constructions requires a separate comparison.
