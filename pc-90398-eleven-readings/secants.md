# A rational certificate for the missing invariant

Use the coordinates and the operations $[\,]_0,[\,]_1$ of [invariants.md](invariants.md). This file specifies a finite exact polynomial check. The supplied scripts carry it out over the rationals, with a second expansion of the moments and a modular check of the final coprimality tests.

## Moment forms

For each permutation $a$ of $(1,3,6)$ take
$$
 d_a=\sum_i a_i^2p_i,\qquad c_i=18/a_i .
$$
The unscaled shifts used here are $d_a+\sum_i c_i\sigma_i q_i$ with sign product one. The average over signs kills all terms except those with the three exponents of $q$ of the same parity $b\in\{0,1\}$. The surviving powers $2k_i+b$ give $W^b\prod_i(U+y_i)^{k_i}$. Average over the six permutations to get $M_j$.

[moments.py](moments.py) separates each coefficient of $W^b U^l$ by its degrees $d,e$ in $p,y$. It lists the monomials in $A,B,V,R,L,H,T$ of bidegree $(d,e)$ and solves a rational linear system for their coefficients. For two zero-sum triples $(1,i,-1-i),(1,j,-1-j)$ the grid $0\le i\le d,0\le j\le e$ suffices by polynomial interpolation and homogeneity. No prior generation theorem is necessary. The forms need not be unique. [algebra.py](algebra.py) verifies the resulting polynomials by expanding **all 24 powers directly** in the two free diagonal entries and three off-diagonal coordinates.

## Relations and elimination

The following expressions vanish by direct expansion using the zero sums, as checked in the script:
$$
\begin{aligned}
 I_1&=AH-2VL+BR,\\
 I_2&=AT-2VH+BL,\\
 I_3&=6(RH-L^2)+A(AB-V^2),\\
 I_4&=3(RT-LH)+V(AB-V^2),\\
 I_5&=6(LT-H^2)+B(AB-V^2).
\end{aligned}
$$
Form the even and odd parts **before** substituting relations for the midpoints. For example $[I_2]_1=-2(H+\beta V)$ and $[I_2]_0=AT-2(VH+\beta J)+BL$. In this section the letters on the right refer to midpoint coordinates. The following instructions and degree checks make the elimination reproducible.

1. Substitute $T=3W^2-3U^3+3UB/2$. Eliminate successively
$$
 \begin{array}{c|ccccc}
 \text{equation set to zero}&[I_1]_1 &[M_7]_1 &[I_2]_1 &[M_6]_1 &[I_4]_1\\
 \text{variable solved for}& L&B&H&R&J .
 \end{array}
$$
Each pivot is a nonzero **constant**. At each step substitute the preceding solved expressions in order. In particular $L=(A\beta+B\alpha)/2$, $H=-\beta V$,
$$
 R=-15(55205678519 V-34180508736 W)/1304981366749,\qquad
 J=3(\alpha T-\beta L)+AB-3V^2.
$$
2. After these operations the three equations $[I_3]_1,[I_5]_1,[M_8]_1$ are a homogeneous linear system in $(V,W)$ with coefficients in $\mathbb Q[A,U]$. Its three two-row minors have degrees $3,2,3$ in $(A,U)$. In each chart $A=1$ or $U=1$ their univariate gcd is one. Thus at any projective point $(A:U)$ the matrix has rank two and $V=W=0$.
3. Use the same substitutions and now $V=W=0$ in $[I_2]_0$ and $[M_9]_1$. The two remaining homogeneous polynomials in $(A,U)$ have degrees 4 and 3. In each chart their gcd is one. They therefore cannot vanish simultaneously except at $A=U=0$.

The gcd tests use rational Euclidean arithmetic. As a cross-check, making the chart polynomials primitive integral, reducing modulo 10007 and checking no degree loss again gives gcd one. In particular the computation does not divide by an angle, a diagonal entry, a product of couplings, a root separation or $J$. The test with order nine removed would end with just the quartic. See [checks.txt](checks.txt).
