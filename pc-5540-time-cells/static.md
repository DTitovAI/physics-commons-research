# Static lower bound by synchronized returns

All local data here are fixed. In particular no time register with growing site dimension and no drive is used. For every $K\ge2$ put
$$
 m=\lfloor\log_2 K\rfloor,\quad n=Km,\quad M=2^m.
$$
For all sufficiently large $K$ and every $0<t\le1$ some static Hermitian nearest-neighbour chain of site dimension 14 and incident strength at most one, from a product input, has at least $e^{cn}$ Schmidt coefficients of size at least
$$
 \exp[-C n^2-C(n^2/\log(e+n))\log(1/t)] .
 \tag{S}
$$
The Hamiltonian may depend on the target parameters, as is appropriate for a pointwise maximum.

## 1. The directed auxiliary matrix

Place two identical tapes on opposite sides of the cut, each ordered away from the cut. A tape has a home site and $K$ blocks of $m$ bits each, least significant first. The input has both homes ready and all bits zero and unmarked. Use the following **directed** local transitions with matrix element one, and let $T$ be their sum. $T$ is an auxiliary matrix only.

The seven bit-site statuses are unmarked, marked, carry, rewind, finish, back and scanner. Each carries a bit. The last five statuses are heads, the first two have no head. A home has three states ready, away and launching. Sites can be padded. The first and last positions of each block are specified by the couplings, not a register.

* The sole central rule changes two ready homes to two launching homes. A launching home moves a head to the first bit and becomes away. On a marked bit the incoming outward head enters as a scanner, on an unmarked bit as carry.
* A scanner leaves a marked bit unchanged on departure and moves one step outwards using the arrival rule just given. With no next bit it is stuck.
* At a carry on the first bit of a block, one choice is to switch to finish without changing that bit. Otherwise (and always at other positions) execute one step of binary increment. A one becomes an unmarked zero and the carry advances to the next unmarked bit of the same block. Overflow at the last bit has no advance rule. A zero turns into a one and the head switches to rewind on that bit.
* Rewind moves one step inwards on unmarked bits leaving unmarked bits behind. At the first bit of that block it changes to carry without changing the bit. Finish moves outwards through the current block, leaving marked bits behind. At its last bit the head becomes back. Back moves inwards on marked bits leaving marked bits behind. On entering the away home it leaves the first bit marked and sets the home to ready.
* Only the explicitly stated increments change bits. Head moves always require a headless arrival site. On the first bit of a one-bit block the first and last rules both apply where specified. The scanner, including the launch into a previously marked block, is distinct from the returning head.

We use **14** states per bit site including the scanner. Each move is a single-site or nearest-neighbour matrix unit, summed over possible local bit values. There are boundedly many rules per site. No unbounded coefficient, distant test or time-dependent operation occurs.

Project onto both homes ready, all tape bits marked and headless, with the recorded bit strings free. This projection factors across the central cut. On any successful history there are exactly $K$ double launches. More launches cannot return since the scanner would reach the end of an already marked tape. Each round fills precisely the next block on each side. A side finishing early waits for the other. For a given terminal word $a\in\{0,\ldots,M-1\}$ in block $j$ the successful local route between launch and readiness is unique. It completes exactly $a$ increments before choosing finish, with no overflow. Its length $l_{ja}$ in single-side transitions (excluding the central launch) is strictly increasing with $a$. It is at most
$$
  C(jm+mM)\le C'n
$$
by counting the two scans and at most $M$ increments of at most $2m+2$ steps. This construction uses a fixed alphabet of 14, hence also any larger alphabet.

## 2. Gram matrix of return times

For fixed small $\beta>0$ consider $\exp(\beta tT)$ on the input. Between two central launches, let $u_j$ be the duration available to both sides after the $j$th launch, including the final interval for $j=K$. In time normalized to one, the first launch can wait at the start, so these durations range over $u_j\ge0,\sum_j u_j\le1$ with Jacobian one. The compressed coefficient matrix on the output strings is
$$
 B=(\beta t)^K\int_{\sum u_j\le1,\ u_j\ge0}
       \bigotimes_{j=1}^K v_j(u_j)v_j(u_j)^{\mathsf T}\, d^K u,
 \qquad (v_j(u))_a=\frac{(\beta t u)^{l_{ja}}}{l_{ja}!}.
 \tag{2}
$$
Indeed the single-side ordered simplex has volume $u^{l}/l!$, independently on each side once launch times are fixed. Equivalently a pair of lengths $l,l'$ contributes $\binom{l+l'}{l}$ interleavings. There are no signs. In particular this is a positive matrix of size $M^K=2^n$.

Restrict the positive integral to $[0,1/K]^K$. Each resulting factor is $1/K$ times a principal submatrix of the Hilbert matrix $H_{ij}=1/(i+j+1)$, $0\le i,j\le L=\max_{j,a} l_{ja}$, scaled on both sides by the diagonal $(\beta t/K)^l/l!$. Its smallest eigenvalue before diagonal scaling and the $1/K$ factor is at least $e^{-C(L+1)}$. For example, the inverse of the full matrix has entries
$$
 (-1)^{i+j}(i+j+1)
 {L+i+1\choose L-j}{L+j+1\choose L-i}{i+j\choose i}^2 .
$$
To see the formula, interpolate the rational function $\sum_i b_i/(x+i+1)$ taking values $\delta_{xj}$ at integers $x=0,\ldots,L$. With $P(x)=\prod_{i=0}^L(x+i+1)$ the numerator is $P(j)\prod_{h\ne j}(x-h)/(j-h)$. Taking residues yields the displayed column. Bound the binomials by powers of two and apply the row-sum estimate, then restriction. Since $L=O(n)$ and $K\asymp n/\log(e+n)$, for large $n$ we obtain
$$
 \lambda_{\min}(B)\ge \lambda_*=
 \exp[-C_1 K n(\log(e+n)+\log(1/t))].
 \tag{3}
$$

## 3. Passing to physical static chains

Use the single scalar family
$$
 A(z)=\tfrac{\beta}{2}\big(T-T^\dagger+iz(T+T^\dagger)\big).
$$
At $z=-i$ this is $\beta T$. For real $z\in[-1,1]$ the Hamiltonian $i A(z)$ is Hermitian and static. Choose the constant $\beta>0$ once so the sum of incident term norms is at most one, possible by the bounded rules. Throughout $|z|\le1$ we have $\|A(z)\|\le C_2 n$.

Let $B(z)$ be the same projected coefficient matrix using $e^{t A(z)}$. Truncating the exponential to order $q=\lceil C_3 K n\rceil$ gives a degree-$q$ polynomial in $z$ with uniform matrix-norm error
$$
 \varepsilon\le 2(e C_2 n t/(q+1))^{q+1}
$$
for large $n$. This follows in state norm before reshaping, which dominates matrix norm. Interpolate this polynomial at $-i$ from $q+1$ equispaced real nodes $z_j=-1+2j/q$. Absolute interpolation weights sum to at most $W=(2e)^q$ since numerator factors are at most two and denominator products equal $(2/q)^q j!(q-j)!$. For $C_3$ sufficiently large, $(1+W)\varepsilon<\lambda_*/4$ **uniformly in $t$**. Indeed $\log((q+1)/(e C_2 n))\ge\tfrac12\log(e+n)$ for large $n$ and the coefficient of $\log(1/t)$ also dominates that in (3).

If each physical matrix could be approximated to operator-norm error $\lambda_*/(4W)$ with rank at most $\lfloor(2^n-1)/(q+1)\rfloor$, their interpolating combination would have rank below $2^n$ and approximate $B(-i)=B$ within $\lambda_*/2$. This contradicts (3). Thus at least one single real node has exponentially many singular values at least $\lambda_*/(4W)$. Projection on the two sides cannot increase individual singular values. This proves (S) for a physical static chain. The interpolating combination is only a witness to existence, never a proposed time evolution.
