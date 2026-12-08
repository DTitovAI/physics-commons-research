# Sharp total support of a pure six-ququart distance-three encoder

## 1. The resource being minimized

Let a pure quantum maximum-distance-separable code in the convention of PC-860 have $n$ physical systems of local dimension $q$, logical dimension $K=q^{n-2r}$ and uniform reductions on every $r$ sites for *every* normalized vector of the code. Choose any orthonormal logical basis and any product of local orthonormal bases on the physical output. The encoder support is the sum over logical basis vectors of the number of nonzero output coordinates. It is also the number of nonzero entries of the isometry in these bases. The minimization allows all complex isometries of the indicated parameters and all these basis choices.

**Theorem.** If $r\ge2$ and $n\ge q+r$, every normalized codeword needs at least $2q^r$ coordinates. The total support of any such isometry is at least $2q^{n-r}$. For $(q,n,r)=(4,6,2)$ the minimum is exactly **512**. A single code simultaneously attains the codeword lower bound of **32** for all 16 logical basis vectors.

The quantity being minimized is coordinate support. This does not optimize circuit size, stabilizer rank, or the number of terms in a nonorthogonal tensor decomposition. The previously known length-six parameters are unchanged.

## 2. Lower bound, with arbitrary amplitudes

Measure any codeword in the chosen physical basis. The outcomes are uniform and independent on each choice of $r$ or fewer sites. Prescribe $r-2$ positions to match a proposed full word, an event of probability $q^{-(r-2)}$. Conditional on this event choose another $q+2$ sites. Their match indicators with the word are pairwise independent with success probability $1/q$. If $J$ is their sum, $(J-1)(J-2)$ is nonnegative at every integer, so

$$
\Pr(J=q+2)\le
\frac{(q+2)(q+1)/q^2-2(q+2)/q+2}{q(q+1)}
=\frac{1}{q^2}\,\frac{q^2-q+2}{q(q+1)}.
$$

Consequently each full-word probability is at most $c_q q^{-r}$ with $c_q=(q^2-q+2)/(q(q+1))<1$. Each of the $q^r$ disjoint bins prescribed by one fixed choice of $r$ positions has probability $q^{-r}$ and must contain at least two words. Sum over logical inputs to obtain the claimed total support. For $q=4$ the factor is $7/10$.

This argument also excludes any representation in which fewer terms account for almost all the mass. If $q^r\le k\le2q^r$, the probability outside any $k$ words is at least $(1-c_q)(2q^r-k)/q^r$. In each bin the maximum fraction of the bin mass on $j$ selected entries is bounded by $\min(1,jc_q)$. The first entry in this envelope contributes $c_q\ge1/2$, the second $1-c_q$, and further entries zero. Allocating the first entries before the second gives the inequality.

## 3. An encoder attaining equality

Identify a six-ququart word with a 12-bit integer, two successive bits per digit. In the following construction the least significant digit is site 0. Reversing the order just permutes the sites. Let $t\in\mathbb F_2^9$ be represented by an integer from 0 through 511 with bits $t_0,\ldots,t_8$ from low to high. Its upper four bits give a logical label $\ell=\lfloor t/32\rfloor$. Define $L(t)$ as the exclusive-or of the entries with $t_i=1$ in the following zero-indexed list.

~~~
3043, 2239, 1636, 1013, 2605, 10, 21, 34, 68
~~~

Use the binary quadratic form
$$
Q(t)=t_1t_6+t_2t_7+t_2t_8+t_3t_8+t_4t_5+t_4t_7+t_4t_8 .
$$
Place $(-1)^{Q(t)}$ at $(\ell,L(t))$ and zero elsewhere. Divide the resulting array by $\sqrt{32}$ for the normalized encoding. The checker reads the unnormalized integer array. The nine generators are independent, as checked by the 512 distinct outputs of $L$.

Fix a two-site erasure set $S$. Split the generating map into row $R(t)=(\ell,L(t)_S)$ and column $B(t)=L(t)_{S^c}$. For each of the 15 choices both maps have one-dimensional kernels, spanned respectively by $u$ and $v$, and

$$
Q(u+v)+Q(u)+Q(v)=1\pmod2.
$$

These small finite assertions can be checked by enumerating $t=1,\ldots,511$ in [encode.py](encode.py). The actual kernel pairs are printed in [verification.txt](verification.txt). In particular $u$ and $v$ are distinct. The joint image of any coset of their span gives a two-by-two rectangle, with no shared row or column between different cosets. The parity of the sum of the four phases is one since the second difference of a quadratic is its polar form. Hence the two rows have zero dot product and squared norm two. The resulting 256-by-256 matrix has row Gram $2I$.

After dividing by $\sqrt{32}$ these Grams state exactly that the reduction of $|\psi_\ell\rangle\langle\psi_{\ell'}|$ to $S$ equals $\delta_{\ell\ell'}I_{16}/16$. Taking traces verifies orthonormality. Sesquilinearity gives the required uniform reductions for arbitrary normalized superpositions. This proves the upper bound of 512 entries. The raw tensor is checked a second way by accumulating all 15 integer Grams independently of $L$ and $Q$.

## 4. Comparison to earlier work

[The previous contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/249) studied binary stabilizer rank, nullity and rotation restrictions. Its [length-six control](https://github.com/DTitovAI/physics-commons-research/blob/6b0e80870cfc5a72b0e44a30c50e461e815984c3/pc-860/make_control.py) has one sign at every one of the 65,536 positions in its displayed basis. Here the new file has 512 nonzero entries, a factor of 128 fewer. This is a comparison to that particular representation, without claiming that the old code itself could not be sparsified. The proof above minimizes over all codes. The numerical length objective of PC-860 stays at six.

The [source notes](README.md) distinguish known code parameters, the classical probability argument and the claims for which review is requested.
