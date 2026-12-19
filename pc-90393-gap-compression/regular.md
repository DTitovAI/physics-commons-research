# The regular inverse lemma

Use the notation of [the proof](proof.md). Uniformly in odd $N$, for some absolute $A\ge1$ the regular inverse obeys
$$
 \|H_0 C_0\|_\infty\le A N/\log N,\qquad
 |\operatorname{Pf}((H_0)_{U,U})|\le A^{|U|/2}
$$
for every even subset $U$ of sites, including nonconsecutive subsets. In particular the entries are bounded.

## Symbol

The regular matrix $Q_0$ has zero row sums. Thus $H_0$ acts by the reciprocal multiplier on nonconstant modes and by zero on constants. On a mode with argument $\alpha=2\pi k/N$, $1\le k<N$, put $y=1-\cos\alpha$. From (5), summing the finite geometric series as in #3544,
$$
 \lambda_{Q_0}(\alpha)=i\sin\alpha\, J(y),\quad
 J(y)=\int_0^\infty\frac{x\tanh(Nx/2)}{y+\cosh x-1}\,dx .
$$
Indeed the two exponentials give equal sine contributions after subtraction, and twice the forward sine sum is $(1-e^{-Nx})\sin\alpha/(\cosh x-\cos\alpha)$. At the first harmonic, integrating from $2\pi/N$ to 1 gives $J(y)\gtrsim\log N$ for large $N$, since the integrand dominates a constant times $1/x$ there. This gives the first assertion, increasing the constant for small sizes. Also $J(2)$ is bounded below uniformly by restricting to $[1,2]$.

## Decomposition

Approximate the integral for each fixed odd $N$ by finite positive sums $J_m(y)=\sum w_j/(y+t_j)$ with distinct $t_j>0$, converging at all the required positive arguments and at 2. Take $J_m(2)\ge J(2)/2$. Write $W=1/J_m$. Then
$$
 W(y)=a+by+\sum_j c_j y/(y+s_j),\qquad a,b,c_j\ge0,\quad s_j>0.
$$
There is one simple zero between successive negative poles of $J_m$, by strict decrease and the one-sided limits, exhausting its numerator. Hence the residues of $W$ are negative. Match them with the displayed fractions, then use $W(0)$ for $a$ and the slope at infinity for $b$. Consequently
$$
 \frac{W(y)}{y(2-y)}=
 \frac{W(2)}{2(2-y)}+\frac{a}{2y}+
 \sum_j\frac{c_j}{(2+s_j)(y+s_j)} .
$$
The nonnegative weights of the fractions sum to at most $W(2)$, uniformly bounded. Multiplying by $-i\sin\alpha$ gives the approximating inverse symbol. Assign zero at the constant mode throughout.

## Real-space kernels and minors

For $t=\cosh u-1>0$, $q=e^{-u}$, the symbol $-i\sin\alpha/(y+t)$ has upper entries at offset $1\le k<N$ equal to
$$
 -\frac{q^k-q^{N-k}}{1-q^N}.
$$
This follows by expanding $2\sum_{\ell\ge1}q^\ell\sin(\ell\alpha)$ and grouping modulo $N$. These entries have modulus at most 1 and total variation at most 2 as a function of positive offset. The same holds as $t\downarrow0$ with the assigned constant mode. For $-i\sin\alpha/(2-y)$, shift the angle by $\pi$ and reverse sign in the preceding series. Since $N$ is odd, the limit has upper entries $(-1)^k$, from $(-1)^k(q^k+q^{N-k})/(1+q^N)$. Even $N$ would have a pole at the alternating mode.

Thus the approximate inverse is the sum of a skew matrix with upper entries of uniformly bounded size and variation in the offset, and a bounded multiple of the skew sign matrix conjugated by $\operatorname{diag}((-1)^i)$. For either part separately, dropping the diagonal signs, take an arbitrary ordered principal submatrix of size $2p$. Keep its first column and replace every subsequent column by the difference with its original predecessor. Each row of the original submatrix has bounded variation, since on either side of its diagonal one samples a monotone sequence of offsets, with only two extra jumps at the diagonal. Hence every new row has bounded Euclidean norm. Hadamard gives a determinant bound $B^{2p}$, hence Pfaffian bound $B^p$, for an absolute $B$. The Pfaffian of the sum splits over even subsets and their complements with signs, by grouping matchings by the part used. There are at most $4^p$ terms. Pass to the limit at fixed $N$ to conclude with $A\ge4B$.
