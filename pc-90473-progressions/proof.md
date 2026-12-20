# Linear-density local stability on finite periodic grids

## 1. Results

Use the grid, support, unnormalized autocorrelation and Jacobian $J_T$ of [PC-90473](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90473). Call a support good if $J_T$ has full column rank at almost every real signal on it. Let $p_0$ be the unique root in $(0,1/2)$ of
$$
 (1-p_0)^4=p_0^3,\qquad .45029952<p_0<.45029953.
$$

**Theorem.** For every fixed number $d$ of cyclic factors and every fixed $\alpha<p_0$, uniformly for $1\le t\le\alpha N$, a uniform support of size $t$ is good with probability tending to one as $N\to\infty$. In a cyclic group of odd prime size $P$, **every** support of size at most $(P+1)/2$ is good.

These are partial answers to [Zhang and Zhang, §6.2](https://arxiv.org/pdf/2611.40405v1#page=15). Their Theorem 3.2 covers fixed sublinear powers and is used below for the sparse end. As in their Proposition 3.1, one full-rank witness, possibly with zeros on the allowed sites, suffices because some real polynomial minor is then nonzero. Even a complex specialization of the polynomial works. In that case the polynomial autocorrelation still uses multiplication with no conjugation. Local Lipschitz stability here has no uniform bound on its constant.

## 2. Prime cyclic grids

Write $u_i$ for the distinct $P$-th roots indexed by the support and $D(z)=\prod_i(z-u_i)$. Set $x_i=1/(u_iD'(u_i))$. For $X_j=\sum_i x_i u_i^j$ we have $X_j=0$ for $1\le j\le t-1$ by interpolation of $z^{j-1}$ and comparison of its leading coefficient in degree $t-1$. For $0\le j<t$,
$$
 X_{-j}=-[z^j]\,1/D(z)=-h_j(u_1^{-1},\ldots,u_t^{-1})/D(0),
$$
by partial fractions, with $h_j$ the complete homogeneous polynomial. Sending a primitive root to $1$ modulo $P$ is a well-defined homomorphism on the cyclotomic integer ring since $1+z+\cdots+z^{P-1}$ is its minimal polynomial (shift by 1 and apply Eisenstein). Under this map $h_j$ becomes $\binom{t+j-1}{j}$, nonzero as $t+j-1<P$. Thus none of these opposite values vanish.

For a kernel tangent $y$ write $Y_j=\sum_i y_i u_i^j$. Fourier transformation of the autocorrelation gives $X_jY_{-j}+X_{-j}Y_j=0$. Consequently $Y_0,\ldots,Y_{t-1}=0$ and the ordinary Vandermonde matrix gives $y=0$. This proves the second assertion. It uses no generic change of sparsifying basis.

## 3. Two orientations of an interval

Put $L=k+1$. In a cyclic row set of size $n>2L$, consider columns labelled by an integer start $s$ modulo $n$ and a sign, at most one of each sign at each start. In rows $s+\ell$, $0\le\ell\le k$, place $x_{k-\ell}$ for the plus sign and $x_\ell$ for the minus sign, and zeros elsewhere. There is also a line version with integer starts and a fixed interval of retained rows. Entries outside those rows are discarded.

**Lemma.** If the columns admit an injection into eligible rows, the matrix has full column rank over the rational function field in the $x_j$, provided on the circle at least one row is spare.

**Proof.** Specialize $x_j=z^{(4j-2k+1)^2}$. The exponent for row $u$ lifted to $[s,s+k]$ is $16(u-c)^2$, with centers $c=s+k/2+1/4$ and $s+k/2-1/4$, respectively. The centers are distinct, and both endpoints are nondecreasing in center order. Minimize the total exponent over injections into *any* rows. On the line every minimum preserves strict center order. An inversion permits exchange of the assigned rows inside both intervals and decreases cost by strict quadratic rearrangement. Truncation by the common row interval does not affect this argument.

On the circle lift the matching periodically to the integer line, repeating centers and assignments with period $n$. Again an inversion would allow an exchange, repeated in each period. Two copies of the same column cannot form an inversion. Thus the lifted bijection onto its used rows is order preserving. Two minimizing matchings on the same row subset could only differ by an integer shift in the ordered list of lifted used rows. If the shift is positive, choose a gap between successive used rows containing a spare integer. Some column assigned to the lower row in the first matching is assigned at or beyond the upper row in the second. Both assigned lifts are in its interval. Moving to the spare row strictly improves the more expensive of its two assignments by strict convexity. The move retains injectivity modulo $n$, contradicting minimality. Exchange the matchings for a negative shift. Empty column sets present no issue.

The square minor on the minimizing row set therefore has a unique term of lowest exponent. It cannot vanish identically. The spare-row argument is important because mere cyclic order need not determine the winding. ∎

## 4. A deterministic certificate

Translate an occupied progression of length $L$ to $0,g,\ldots,kg$ with $\operatorname{ord}(g)=n>4L$. Use a witness supported on this progression, with coordinate $x_j$ at $jg$. Each coset of $\langle g\rangle$ has cyclic coordinates. Group the cosets of the quotient into pairs $h,-h$ allowing fixed points. The Jacobian splits by these pairs.

For a pair of distinct cosets, take rows $b_h+ug$ and representatives $b_h,-b_h$. A column $b_h+ig$ has start $i-k$ and plus orientation. A column $-b_h+ig$ has start $-i$ and minus orientation. This follows from $J_{v,i}=x_{i-v}+x_{i+v}$, where in this identity the indices are group elements. For a self-inverse coset write $-b_h=b_h+\delta g$. Each column at coordinate $i$ is the sum of a plus column of start $i-k$ and a minus column of start $\delta-i$. We can require full rank of this **unfolded** matrix with two separate columns per site. Restricting its input to equal coefficients in each pair is injective if the unfolded matrix is. Repeated output rows of the folded matrix do not change this implication.

In the anchor coset use $b_0=0$. Reserve rows $-k,\ldots,k$ for the anchors. In the remaining rows $[k+1,n-k-1]$ anchor columns vanish. Other sites have coordinates $i=k+1,\ldots,n-1$, hence unfolded starts $i-k,n-i$ in $[1,n-k-1]$. Apply the line lemma on the remaining rows. The anchor-only minor with rows $0,\ldots,k$ is nonzero as a polynomial by setting $x_0=1$ and all other amplitudes zero. Block triangularity now suffices. Although witnesses for different blocks were analyzed separately, finitely many nonzero polynomial minors are simultaneously nonzero somewhere over the reals, by taking their product.

Here are sufficient conditions using counts of starts with multiplicities. Omit the anchors themselves.
* In every ordinary cyclic block the total is at most $n-1$. In the anchor block the total is at most $n-2k-1$.
* For any interval of $m$ starts the count is at most $m+k$, using cyclic intervals on ordinary blocks and line intervals in the anchor block.
* In the anchor block each prefix or suffix of $m$ start positions has count at most $m$.

Indeed Hall's criterion applies. For a subcollection, split the union of its eligible row intervals into connected components in the row grid. A whole-circle component is covered by the total condition. Otherwise cut at a missing row. In one component, starts from the first to the last span $m$ positions and the union has length $m+k$. On the anchor line this length can be truncated. If only the left edge is clipped, the available length is the last start, covered by the prefix condition. With only the right edge clipped, use the suffix condition. If both are clipped use the total. All single intervals have a retained row. This proves the certificate.

## 5. Finding a suitable progression

Assume $0<\alpha<p_0$. For $0<p\le\alpha$ the ratio
$$
 c(p)=\frac{2\log((1-p)/p)}{\log(1/p)}
$$
has infimum $c_*>1/2$ by the defining inequality for $p_0$, continuity and the limit 2 at zero. Choose fixed $\beta<2$ with $\beta c_*>1$, then choose $\delta>0$ sufficiently small that $(\beta-\delta)c_*>1$ and $\delta<1/2$. First treat $p=t/N\in[N^{-\delta},\alpha]$. Use
$$
 L=\left\lfloor\frac{\beta\log N}{\log(1/p)}\right\rfloor,\qquad b=\lceil\log\log N\rceil .
$$
Decreasing $\delta$ if necessary ensures $L\ge2$. Use all differences $g$ of order $n\ge N^{1/(2(d+1))}$. There are $N-o(N)$ choices because the kernel of multiplication by $r$ has size at most $r^d$ and the sum of these bounds up to the threshold is $O_d(\sqrt N)$. This ensures $n$ dominates $L+b$.

At each of $N$ starting points require the $L$ progression sites occupied and $b$ sites immediately before and after it empty in this direction. Under fixed-size sampling each pattern has probability
$$
 \pi=\frac{(t)_L(N-t)_{2b}}{(N)_{L+2b}}=(1+o(1))p^L(1-p)^{2b}
 \ge N^{-\beta-o(1)}
$$
with falling factorials. The relative approximation follows by expanding at most $O(\log N)$ factors, since both pool sizes grow polynomially. It also holds uniformly for compatible pairs of patterns with the respective union counts.

Let $Z$ count the patterns present. Then $Z/\mathbb E Z\to1$ in probability. For clarity, disjoint footprints have joint probability $(1+o(1))\pi^2$. For a fixed pattern, at most $O(N(L+2b)^2)$ others meet it, and a single meeting costs at most a factor $O(1/p)$ relative to $\pi^2$. Two or more meetings leave at most $O((L+2b)^{4+d})$ choices, since specifying the two index pairs determines a nonzero integer multiple of the other difference and then the start. Their joint probability is at most $\pi$. After dividing by the squared mean the two error terms vanish, bounded respectively by $O((L+2b)^2/(Np))$ and $O((L+2b)^{4+d}/(N^2\pi))$. Incompatible requirements only help. This also accounts for reversed progressions.

## 6. Conditional load bounds

Condition on a particular pattern. The remaining sites are uniformly sampled off its footprint. We bound increasing overload events by independent occupation there at $q=p(1+N^{-1/8})$, up to a factor $1+o(1)$. Indeed the binomial total exceeds or equals $t-L$ with probability $1-o(1)$ by Chebyshev, as the excess of the mean dominates its standard deviation uniformly. Conditional on its size, this set is uniform and can be thinned uniformly. For upper bounds one may fill the fixed empty guards independently as well, except when using their emptiness explicitly in the end estimates.

Write $\lambda=\log((1-q)/q)>0$, $a=2\sqrt{q(1-q)}$ bounded away from one. Uniformly,
$$
 2\lambda L\ge(1+\eta)\log N
$$
for some fixed $\eta>0$. Indeed $\lambda=\log((1-p)/p)+O(N^{-1/8})$ and the floor loses at most $\log(1/p)\le\delta\log N$ in $L\log(1/p)$.

**Ordinary intervals.** Starting at a fixed position, while all source sites for the two orientations are distinct, successive loads are dominated by independent $\operatorname{Bin}(2,q)$ variables. This covers every prefix until the first repetition, a deterministic stopping position. For independent increments $X=\operatorname{Bin}(2,q)-1$, $\mathbb E\exp(2\lambda X)=1$. The exponential martingale stopped on first reaching excess $L=k+1$ bounds the probability of any such overfull prefix by $\exp(-2\lambda L)$. There are at most $N$ possible starts across the blocks. Thus the total probability tends to zero.

**Reflected intervals.** A repetition is possible only in a self-inverse coset. The interval $I$ of starts must intersect its reflection $\delta_h-k-I$ modulo $n$ for the corresponding lift shift $\delta_h$. For length $m\le n$ this allows at most $2(2m-1)$ initial positions, since twice that position is specified up to $2m-1$ possible residues. There are at most $2^d$ self-inverse cosets since the quotient is generated by $d$ elements and its 2-torsion has size equal to the index of twice the quotient. Every site occurs at most twice. The exponential moment of the excess at parameter $\lambda/2$ is at most
$$
 e^{-\lambda m/2}(1-q+qe^\lambda)^m=a^m .
$$
This follows by pairing the $2m$ slots into double or single occurrences, using $(\mathbb E e^{\lambda X/2})^2\le\mathbb E e^{\lambda X}$ for a Bernoulli variable. Summing the tail estimate gives $O_d(e^{-\lambda L/2}\sum_{m\ge1}m a^m)=o(1)$, also on the truncated line.

**Totals and ends.** A whole ordinary block has the same moment bound with $m=n$, so its probability of count at least $n$ is at most $a^n$. The anchor block has at most $2n$ slots and probability at most $e^{\lambda(2k+1)/2}a^n$ of exceeding its allowed total. Summing over at most $N$ blocks still gives $o(1)$ because $n$ grows polynomially and $\lambda k=O(\log N)$. At either end of the anchor block the first $b$ starts are empty in both orientations by the guards. For longer prefixes or suffixes the probability of positive excess is at most $a^m$ by the same double-occurrence bound. The sum over $m>b$ tends to zero.

Thus uniformly conditional on any one pattern its certificate fails with probability $o(1)$. The expected number of present failing patterns is $o(\mathbb E Z)$. Markov's inequality and the concentration in §5 guarantee at least one successful pattern with probability tending to one. There is no union bound over present patterns here.

For $t<N^{1-\delta}$ use [Zhang and Zhang, Theorem 3.2](https://arxiv.org/pdf/2611.40405v1#page=7) with $\varepsilon=\delta$ and $C=1$ above their fixed lower cutoff. Below it center at a uniformly chosen support site. With probability $1-O_d(1/N)$ no two distinct remaining sites are negatives relative to that site, by a union bound for bounded $t$. The unit point mass there gives disjoint nonempty column supports in the Jacobian. Self-inverse offsets just give a doubled entry. This proves the theorem.

## 7. Remaining range

For general grids the result leaves the regime at and above $p_0$, including the endpoint $R$. A failure of the interval certificate does not imply singularity. The prime argument exploits a special cyclotomic evaluation. No assertion of global phase retrieval is made.
