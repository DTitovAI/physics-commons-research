# An explicit family allowing exponentially many coherent amplitudes

Use BB in the full interval of [Theorem B](proof.md). Take **any** binary code of length $N$ and minimum Hamming distance $d$ with $m\ge2$ words, and use the corresponding computational basis vectors. Every mixed state on their span has strictly negative coherent information if
$$
 (m-1)(4/5)^d\le1/8,\qquad
 (9/10)^{d/2}\cdot 19200\,m^4 (N+1)(5+N\log10)<1. \tag{8}
$$
The constants here use the extra structure of binary words. Only the final sign estimate and the row estimate in the proof of B change.

**Single-site calculation.** The receiver sees a binary symmetric channel with crossover $q$. In the environmental dilation, the flip flag $x$ has probabilities $1-q,q$. Conditional on the flag the environmental state of a basis input $b$ is pure with phase-register amplitudes $(\sqrt{1-q},(-1)^b\sqrt q)$, up to a fixed unitary. This follows by taking the independent Pauli operators $X^x Z^z$ with independent Bernoulli parameters $q$ and using orthogonality of the two receiver bits. Hence the norm of the product of the support projections is $1-2q\le\sqrt{3/5}<4/5$ for different letters. The unweighted environment overlap at every $s$ is $(1-2q)^2$, whereas the unweighted receiver overlap is
$$
 q^s(1-q)^{1-s}+q^{1-s}(1-q)^s\ge2\sqrt{q(1-q)}.
$$
Their ratio is at most $\sqrt{9/10}$ throughout the interval. Thus $W_{E,ij}(s_{ij})\le (9/10)^{d/2} w_{ij}$.

**Binary decision.** On the $h$ differing bits of a pair, flip coordinates so the first word is all zeros. The tilted distribution in the test estimate (2) counts ones by a binomial law with some parameter in $(0,1)$. Its mode has probability at least $1/(h+1)$ and is within one of its mean, by the successive probability ratios. The log likelihood ratio, including priors, changes by $2\log((1-q)/q)$ per step. At an interior minimum its mean is zero. At an endpoint the sign of its mean favors the required one-sided bound exactly as in (2). Thus at the mode the minimum of the two weighted probabilities is at least $(q/(1-q))^2\ge1/100$ times their tilted geometric mean. The commuting binary error is at least $w_{ij}/(100(N+1))$.

The nearest-ray argument now gives $\bar I_S\ge d_{ij}^2 w_{ij}/(400(N+1))$. Equations (4) and (7) therefore suffice provided
$$
 (9/10)^{d/2}\cdot 19200\,m^4 (N+1)(5+N\log10)<1.
$$
**Examples.** At $N=4096$ and $d=1639$, (8) holds even for $m=2^{20}=1\,048\,576$. Such codes exist. Greedy selection deletes at most $\sum_{k=0}^{d-1}\binom Nk$ words per choice. See [the integer checks](finite.py) for both the packing and the two strict inequalities. In particular this is an obstruction on a subspace of dimension over one million. It entails no optimization over an arbitrary subspace of that dimension.

**Explicit 26-bit example at the same length.** An algebraic construction also avoids the need to search for a packing. Identify the field of 64 elements with six-bit vectors in a fixed basis. Take all polynomials of degree at most four over that field with four unrestricted lower coefficients and the coefficient of degree four drawn from any fixed set of four field elements. Evaluate at all 64 field elements. Replace each value $a$ by the 64-bit string $(a\cdot x)_{x\in\mathbb F_2^6}$ using binary dot products in the fixed basis. Two distinct polynomials agree at at most four positions, and two different inner strings differ at exactly 32 positions by linearity. Thus the resulting $4\cdot64^4=2^{26}=67\,108\,864$ binary words have length $4096$ and minimum distance at least $60\cdot32=1920$. The same integer checks verify (8). This is a Reed–Solomon evaluation followed by a binary Hadamard encoding. The new assertion here is the coherent-information obstruction on the entire span.

As $N$ tends to infinity take $d=\lceil 2N/5\rceil$ and $m=2^{\lfloor 3N/400\rfloor}$. The rate $3/400=0.0075$ is in bits per physical qubit. The second inequality holds eventually because $2^3 (9/10)^{20}<1$ after taking the exponential base to the hundredth power. The first holds since $2^{3}(4/5)^{160}<1$ per 400 sites. Greedy selection works here too:
$$
 \sum_{k<2N/5}\binom Nk\le (5/3)^N (3/2)^{2N/5}
$$
by weighting the summands by $(2/3)^k$. The right side times $2^{3N/400}$ grows strictly slower than $2^N$. This is a sufficient size regime for the obstruction, with no claim of optimal rate.
