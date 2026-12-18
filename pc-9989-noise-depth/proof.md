# How geometry changes exact entanglement death under local depolarization

Denis Titov · Independent researcher · PC-9989

## 1. Statements

Write $a=1-p$ and $\Delta_a(X)=aX+(1-a)I\,\mathrm{Tr}(X)/2$. A layer consists of disjoint nearest-neighbour unital channels followed by $\Delta_a$ at every site, including idle sites and the last layer. We start with zeros.

**Theorem 1.** On a square lattice, if

$$
0<a<1,\qquad a^{10}(1+a^2)\ge1,                                      \tag{1}
$$

there are outputs with a negative partial transpose (NPT) at **each integer depth $d\ge2$**. Even unitary two-site gates suffice. In particular $p=3/50$ is a fixed counterexample. The construction embeds in every higher dimension. For each of these depths the supremum, over sizes and circuits, of the trace distance to the fully separable set is one.

**Theorem 2.** On a path or cycle for each fixed $p>0$ there is a finite depth past which all the outputs are exactly fully separable, uniformly in length. This also holds for arbitrary product inputs.

**Theorem 3.** At fixed $p=3/50$ on square grids of $n$ qubits, the worst-case depth to exact full separability is $\Theta(n)$. For trace distance at most any fixed $\epsilon\in(0,1)$ from the fully separable set it is $\Theta(\log n)$. These orders already hold when all intended gates are unitary.

The first theorem answers the universal question on the [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9989) in the negative. The second isolates the minimum spatial dimension for a counterexample on the usual cubic lattices. Condition (1) is sufficient. We do not claim a sharp noise threshold in the plane. For orientation, $a\le1/3$ already gives separability in any dimension at the last step alone, by measuring a uniformly random Pauli axis and preparing its outcome state (plus extra mixing when needed).

## 2. A planar circuit carrying one weak global correlation

Use a $2L$ by $L$ rectangle with $L=2^h$, $K=L^2$, and pair sites $(2i,j),(2i+1,j)$ into horizontal dominoes. Extra sites in a larger square may idle. A Pauli word means a tensor product with implicit identities. In the first layer preserve the qubit at $(0,0)$ and replace every other input by the maximally mixed state, using product channels within each domino. These are unital even on the root domino. After the noise the density matrix is

$$
2^{-2K}(I+a Z_{(0,0)}).
$$

We will remove all the replacement channels in Section 4. For now, a token denotes a $Z$ in the one nonidentity word. Across an edge from a token to an empty position, use a CNOT with the **empty position as control**, so the word gains a $Z$ there and retains the original token. A SWAP moves a token. To split across distance $\ell$, use this CNOT and then $\ell-1$ SWAPs to move the new token out along the segment. There are two tokens after **each** of these layers. These are statements about conjugation of operators.

At scales $s=L,L/2,\ldots,2$, partition into $2s$ by $s$ cells. At entry each cell has just its upper-left token. Within every cell simultaneously:

1. Split to the right by $s$ sites.
2. From both positions, split downwards by $s/2$ sites in parallel.

The paths lie in the cells and the vertical paths are in distinct columns. The resulting four positions start the four half-scale cells. At exit from the smallest scale each domino has its left token only. For $L=1$ there are no splits.

Noise multiplies the word by $a$ per token per layer. Each cell costs $2s+4(s/2)=4s$ hits. Summing over $4^j$ cells at $s=L/2^j$, with the initial hit and a final decoding layer still to come, gives

$$
W=1+4(K-L),\qquad d_0=1+3(L-1)+1=3L-1.                             \tag{2}
$$

Here $W$ excludes decoder noise, which we evaluate as a matrix. Insert $t$ idle layers immediately after initialization if desired. For any $d\ge2$ choose the largest dyadic $L$ with $d_0\le d$. Then $t=d-d_0<3L$ and $W+t<4K$.

## 3. The last noisy layer

In computational input order $00,01,10,11$ let the columns of the unitary $U$ be $|00\rangle,|\Psi^+\rangle,|11\rangle,|\Psi^-\rangle$, with $\Psi^\pm=(|01\rangle\pm|10\rangle)/\sqrt{2}$. Use $U$ on every domino. In tensor shorthand,

$$
U(ZI)U^\dagger=H=(ZI+IZ+XX+YY)/2,\quad
H_a=\Delta_a^{\otimes 2}(H)=(aZI+aIZ+a^2XX+a^2YY)/2.
$$

Thus the **post-noise** state and the partially transposed block (second qubit transposed) are

$$
\rho=4^{-K}(I+a^{W+t}H_a^{\otimes K}),\qquad
H_a^\Gamma=
\begin{pmatrix}a&0&0&a^2\\0&0&0&0\\0&0&0&0\\a^2&0&0&-a\end{pmatrix}.
$$

The latter has nonzero eigenvalues $\pm r$, $r=a\sqrt{1+a^2}$. Transpose all right endpoints and take one negative eigenvector and $K-1$ positive ones. The eigenvalue is $-\delta$ where

$$
\delta=4^{-K}(a^{W+t} r^K-1)>0,
\qquad a^{W+t}r^K=a^{W+t-4K}(a^5\sqrt{1+a^2})^K>1.                     \tag{3}
$$

The strict inequality holds even at equality in (1). For $a=47/50$ the left side of (1) is $247689313698523700741/244140625000000000000$. Full separability would imply positivity under this transpose, since transposing individual positive factors preserves positivity.

The mixed-helper example illustrates why approximate mixing need not suffice. Every reduced state omitting a whole domino is maximally mixed. The trace distance to the maximally mixed state is exactly $\tfrac12 a^{W+t}((a+a^2)/2)^K$ by the four eigenvalues $\pm a,\pm a^2$ of $H_a$.

## 4. Deterministic unitary gates and robustness by repetition

Replace the first layer by a Hadamard on each helper and identity on the root, grouped as two-site unitaries. Up to the decoder the computational diagonals agree with those in Section 2. They start equal before the first noise, the gates are permutations thereafter, and the diagonal after local depolarization depends only on the earlier diagonal.

Let $Q$ be the rank-one projector on the vector used in (3) and $F=Q^\Gamma$. Each local vector is real in the span of $00,11$. Its projector after partial transpose has diagonal entries on $00,11$ and a real symmetric exchange on $01,10$. After the adjoint noise (the same noise), the two single-excitation diagonal entries are equal and the only off-diagonal entries remain that exchange. This follows also by expanding the channel into trace-and-replace maps on either qubit. Consequently **the columns of $U$ diagonalize this noisy local witness**. Pulled back through the whole last layer, $F$ is diagonal. Its expectation on the unitary construction is exactly $-\delta$ too. This proves NPT by a test vector, without asserting that the state or its spectrum stayed the same.

For fixed depth put $M$ independent rectangles side by side. The same witness has operator norm at most one since partial transpose preserves Hilbert-Schmidt norm. Measure $F$ on each rectangle and test whether the average is below $-\delta/2$. Under the constructed product of outputs the mean is $-\delta$ on each, so rejection probability is at most $\exp(-M\delta^2/8)$ by the bounded-sum inequality. For any fully separable competitor, after measuring any previous rectangles the rest is still a mixture of products. Hence the conditional mean on each new rectangle is nonnegative. For $X\in[-1,1]$ with conditional mean $\ge0$, convexity gives $\mathbb E[e^{-\lambda X}\mid\mathrm{past}]\le\cosh\lambda\le e^{\lambda^2/2}$ for $\lambda>0$. Iteration and $\lambda=\delta/2$ give the same upper bound on acceptance. The first bound follows by the usual centered range-two estimate, or by integrating the tilted variance $\le1$ twice for the centered log moment generating function. The difference in test probabilities lower bounds trace distance, giving

$$
\inf_{\tau\ \mathrm{fully\ separable}}\tfrac12\|\rho_{\rm unitary}^{\otimes M}-\tau\|_1
\ \ge\ 1-2\exp(-M\delta^2/8).
$$

This test defines a mathematical witness after the circuit. No measurements, conditional gates or fresh pure ancillas are used in the circuit. The number of rectangles can be very large.

## 5. Why a line is different

Fix $0<a<1$ ($a=0$ is immediate) and depth $d\ge2$. We adapt the hypercontractivity and connected-set method of [Nelson et al., Sections 4–5](https://arxiv.org/abs/2610.00548). The changes that matter here are a signed reconstruction with a cost of three per occupied site and a multiscale one-dimensional support count.

### 5.1. Sufficient positivity test

Choose independently at each site $i$ an axis with sign $u_i\in\{\pm X,\pm Y,\pm Z\}$, with uniform measure. For the output $\rho$ put

$$
Z(V)=\mathrm{Tr}\!\left(\rho\prod_{i\in V}(I+3u_i)\right)
=\sum_{S\subseteq V}w(S),\qquad
w(S)=3^{|S|}\mathrm{Tr}\!\left(\rho\prod_{i\in S}u_i\right).
$$

All factors act on their own sites. If $Z(\mathrm{all})\ge0$ for all choices, we have an exact separable decomposition

$$
\rho=\mathbb E_u\, Z(\mathrm{all})\bigotimes_i (I+u_i)/2.
$$

Indeed the one-site identity holds on each member of the Pauli basis by averaging the six directions, hence it tensorizes. The weights integrate to one. On the graph joining sites at physical distance at most $2d$, $w(S)$ factors over the connected components of $S$. Their backward cones cannot share gates, their final input supports are disjoint, and the input is product. The weight of the empty set is one.

### 5.2. A bound retaining both density and spacings

For a connected nonempty $S$ of size $k$, order the sites along the line with consecutive gaps $g_1,\ldots,g_{k-1}\le2d$. On a ring, cut at the only gap larger than $2d$ if one exists, and otherwise cut at any gap. Two gaps larger than $2d$ would disconnect the set. For a singleton take no gaps. Set $m=\lfloor d/2\rfloor$.

Propagate $\prod_{i\in S}u_i$ backwards through the output-side $m$ layers. At the noise application with $t=0,\ldots,m-1$ later layers already crossed, the support of **every** Pauli word present covers $S$ by its radius-$t$ neighbourhood. Indeed, the adjoint of a local gate fixes identity and preserves tracelessness since the gate is trace preserving and unital. An active pair can therefore expand only into active pairs, or vanish. Along every nonzero path each previous active position has a descendant at distance at most one per layer in the backward direction. Cancellations do not add new paths.

Thus each word has weight at least the maximum of

$$
1,\qquad k/(2t+1),\qquad \#\{i:g_i>2t\}.
$$

For the third count, mark the sites just following the indicated gaps. No arc of length $2t$ contains two marks, including across the cut on a ring. A ball covering a whole small ring has no such pair either. Use the average of the three bounds. In normalized Schatten 2-norm Pauli words are orthonormal, so the noise contracts by at most $a$ to that average power. All intervening adjoint gates are contractions in every normalized Schatten norm (unital complete positivity gives the operator norm bound, duality gives the trace norm bound, then interpolate). Summing over $t$, the contribution from a gap inside the average is exactly $\min(m,\lceil g_i/2\rceil)$. Thus the total power is at least
$$
\frac13\left(m+k H_m+\sum_i \min(m,\lceil g_i/2\rceil)\right)
\ \ge\ \frac13\left(m+k H_m+\sum_i g_i/6\right).                       \tag{4}
$$
Here $H_m=\sum_{t=0}^{m-1}1/(2t+1)$. The last bound uses $m\ge d/3$ and $g_i\le2d$.

For the remaining $d-m$ layers use qubit hypercontractivity in normalized Schatten norms ([King, Corollary 2](https://arxiv.org/abs/1210.8412)). Each depolarizing layer maps exponent $b$ to $1+(b-1)/a^2$ with norm at most one. From exponent 2 we reach $q=1+a^{-2(d-m)}$. Finally the full operator acts on at most $(2d+1)k$ sites times identities. Its operator norm is at most its normalized $q$-norm times $2^{(2d+1)k/q}$. This bounds its expectation in any input. We obtain

$$
|w(S)|\le a^{m/3}\Big[3\cdot 2^{(2d+1)/q}a^{H_m/3}\Big]^k
            \prod_i a^{g_i/18}.                                     \tag{5}
$$

### 5.3. A size-independent positivity induction

Write $B=4d+1$, $\eta=1/B$, $h=3e^2 2^{(2d+1)/q}a^{H_m/3}$ and $G=\sum_{g\ge1}a^{g/18}$. For any fixed site $x$, summing (5) over connected sets containing $x$ gives

$$
\sum_{S\ni x,\ S\ {\rm connected}} |w(S)|e^{2|S|}
\le a^{m/3}\sum_{k\ge1}k h^kG^{k-1}
=\frac{a^{m/3}h}{(1-hG)^2}\quad (hG<1).
$$

Indeed $x$ has at most $k$ positions in the ordered list, and a gap list then determines all sites, using a fixed orientation on the ring. Overcounting is harmless. For fixed $a$, $G$ is finite, $H_m$ diverges and $(2d+1)/q\to0$. Thus for all sufficiently large $d$ we have $hG<1$ and the last bound is at most $\eta$.

Induct on $|V|$ to show positivity and $Z(V)/Z(V\setminus\{x\})\ge1-\eta$ for every $x\in V$. Start with $Z(\varnothing)=1$. Separating the component containing $x$ gives, with $N[S]$ the closed graph neighbourhood,

$$
Z(V)=Z(V\setminus\{x\})+
\sum_{x\in S\subseteq V,\ S\ {\rm connected}} w(S)\,Z(V\setminus N[S]).
$$

By induction delete at most $B|S|$ sites from $V\setminus\{x\}$. The ratio of the last $Z$ to the first is positive and bounded by $(1-\eta)^{-B|S|}\le e^{2|S|}$. The absolute value of the normalized sum is at most $\eta$, proving the induction. This completes Theorem 2. In two dimensions the analogous single-ball denominator grows quadratically in $t$, and its reciprocal sum need not diverge. Theorem 1 exhibits the actual obstruction.

## 6. Exact versus approximate depth on square grids

Define each depth as the least integer from which the condition holds for **all** circuits at every equal or greater depth. We use square grids ($n$ a square), allowing unused sites to idle. Write $a=47/50$ for the lower bounds and $z=a^{10}(1+a^2)$. The key is to wait **before** growing the support. Equation (2) and the exact identity in (3) hold for any $t\ge0$, irrespective of the padding choice in Section 2.

Choose $K=L^2$ a large power of four and $d=K/16$, so $t=d-(3L-1)\ge0$ once $L\ge64$. Since $W+t-4K=d-7L+2\le d$,
$$
a^{W+t}r^K\ \ge\ a^{K/16} z^{K/2}=(a z^8)^{K/16},\qquad a z^8>1.
$$
The strict rational comparison is also checked in the accompanying script. In particular $\delta\ge4^{-K}$ for all sufficiently large such $K$.

* For the exact lower bound take the largest such power $K$ with $4K\le n$. A $2L$ by $2L$ square fits. We have $K>n/16$, so entanglement persists at a depth $>n/256$.
* For the trace-distance lower bound use $M=K\,16^K$ copies. A square of side $2L\lceil\sqrt M\rceil$ suffices and has at most $16KM$ sites. By Section 4 the distance is at least $1-2e^{-K/8}$. Take the largest power $K$ of four with $16K^2 16^K\le n$. The next fails, so $\log n<\log(16(4K)^2 16^{4K})=O(K)$. Thus the distance tends to one even at depths of order $\log n$. Discarding extra sites preserves the class of separable states and cannot increase distance.

The following upper bounds apply to all geometries for fixed $0<a<1$. Use normalized Schatten norms and let $X=2^n\rho$ with Pauli expansion $I+\sum_{P\ne I}b_P P$. The traceless subspace contracts in norm 2 by at least the factor of decay given by $a$ per layer, i.e.
$$
\sum_{P\ne I}|b_P|\le\sqrt{4^n-1}\,\|X-I\|_2
\le \sqrt{(4^n-1)(2^n-1)}\,a^d.
$$
When this is at most one, write the state as a convex mixture with weights $|b_P|$ of $2^{-n}(I+\mathrm{sgn}(b_P)P)$, with the balance on the maximally mixed state. These states are diagonal in local product bases. Thus $O(n)$ depth suffices exactly.

For the approximate upper bound apply the same hypercontractivity as in Section 5, now forwards from exponent $1+a^{2d}$ to 2. The initial operator is $2^n$ times a rank-one projector. Consequently
$$
\tfrac12\mathrm{Tr}|\rho-I/2^n|\le\tfrac12\|X-I\|_2
=\tfrac12\sqrt{\|X\|_2^2-1}
\le\tfrac12\sqrt{2^{2n a^{2d}/(1+a^{2d})}-1}.
$$
This is below any fixed positive tolerance for $d\ge C(a,\epsilon)\log n$ and all large $n$. The upper bounds hold also for nonunitary unital gates. The lower bounds give the converse orders at the specified fixed noise strength. There is no inference of efficient experimental detection of the exponentially small signal in one large rectangle.
