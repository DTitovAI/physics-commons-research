# 1. A finite test with free and periodic faces

## Conventions and the two tails

Work in three dimensions with probability Haar measures, one independent oriented link per positive edge, inverse on reversal, and weight $\exp(b S)$, $S=\sum_p\operatorname{ReTr} U_p$, one term per unoriented unit square. Here $G=SU(N)$, $N=2,3$, and $b>0$. A length $d$ means $d$ edges, either an interval with $d+1$ vertices (F) or a circle with $d$ vertices (P). Periods used below are at least three. Include every square of the indicated product graph, with full weight also at a free face.

Fix a direction and a finite transverse section $\Sigma$ with either choice in each coordinate. For a spatial configuration $X$ let $V(X)$ be the weight from the squares of that section. Put $a=\sqrt V$ and take the raw transfer operator on the product Haar space with kernel
$$
 T(X,Y)=a(X)a(Y)\exp\left(b\sum_e\operatorname{ReTr}(X_eY_e^*)\right).
$$
It commutes with simultaneous vertex gauge transformations. Let $\Pi$ be their Haar projection and call its range the physical space. The kernel is positive semidefinite by the power series in the real matrix inner product, or by the Gaussian features of [part 3](3-paths.md). Compactness and the integrable diagonal give trace class. Strict kernel positivity gives a simple top eigenvalue $\lambda>0$ with a positive unit eigenfunction $\Omega$. Indeed taking the modulus strictly improves the Rayleigh quotient for a sign-changing real vector, and application of the kernel makes a nonzero nonnegative vector strictly positive. Simplicity puts $\Omega$ in the physical space.

Use $K=T/\lambda$ and $u=a/\langle\Omega,a\rangle$. Let $r_i$ be all the physical eigenvalues of $K$ except the leading one, with multiplicities and orthonormal eigenvectors $v_i$. Put
$$
 R_t=\sum_i r_i^t,\qquad B_t=\sum_i |\langle v_i,u\rangle|^2 r_i^t .
$$
Here $0\le r_i<1$, $t\ge1$, and $B_0=\|u\|^2-1$ includes the null space. Fix temporal gauge by successive changes of variables along the transfer axis. In F all transfer links disappear, leaving a factor $a$ at each end in addition to the half weights in $T$. In P the last set of links averages one endpoint by $\Pi$. Thus the physical partition functions satisfy
$$
 Z_F(t)=\lambda^t\langle\Omega,a\rangle^2(1+B_t),\qquad
 Z_P(t)=\lambda^t(1+R_t).
$$
Both formulas use the same section. In particular a periodic factor always involves the physical trace.

## The test

Define
$$
 1+p(t;\Sigma)=\frac{Z_F(t)Z_P(t)}{Z_F(2t)}
 =\frac{(1+B_t)(1+R_t)}{1+B_{2t}}. \tag{1}
$$
Take any integer $s\ge3$. Use the three sections of side lengths $2s,2s$ with boundary types FF, FP, PP. The test is
$$
 \max_\Sigma p(s;\Sigma)\le\rho,\qquad 0<\rho\le1/25. \tag{2}
$$
Permutations cover PF and all choices of transfer axis. Each quantity in (2) uses three finite integrals. No eigenvectors enter the test.

Suppress $t$ in the subscripts. Monotonicity gives $p\ge R$. Since $r_i\le R$, $B_{2t}\le RB$ and $R_{2t}\le R^2$. Equation (1) implies $R+B\le p(1+RB)$. For $p<1$,
$$
 B\le(p-R)/(1-pR)\le p.
$$
If $p\le1/\sqrt 3$ this gives
$$
 p(2t;\Sigma)\le R^2+(1+R^2)RB\le p^2 . \tag{3}
$$
For the last step use $R(1+R^2)\le(p+R)(1-pR)$, since $R^3+pR(p+R)\le3p^3\le p$.

## Enlarging one transverse coordinate

Let $i$ be the transfer axis in (1) at time $n$, and let $j$ be the axis to lengthen. For fixed other two lengths and types, denote by $F_j^A(d)$ the log partition function with length $d$ and type $A$ in direction $j$. For $d\ge2n$ and $q=d/(2n)$, the same transfer formulas in direction $j$ give
$$
 F_j^A(d)=F_j^A(2n)+(q-1)F_j^P(2n)-E_j^A,
$$
$$
 E_j^A=\log\frac{1+S_A(2n)}{1+S_A(d)}
              +(q-1)\log(1+R_{2n})\ge0,\qquad S_F=B,\quad S_P=R . \tag{4}
$$
This keeps the free surface constant exactly once.

Take the signed sum of (4) in $\log(1+p)$ for the three lengths and types $n^F,n^P,(2n)^F$ along $i$, with signs $+,+,-$. The first two errors decrease the answer. The only error requiring a bound has perpendicular section $(2n)^F,v^D$, where $v^D$ is the unchanged third direction. Suppose $p(n;\Sigma)\le x<1$ for all types on sections of lengths $2n,v$, in any orientation. For this last error both $B_{2n}$ and $R_{2n}$ are at most $x^2$ by the estimates before (3). Thus the error is at most $q\log(1+x^2)$. The two base log ratios together cost at most $q\log(1+x)$. We obtain
$$
 p(n;d^A,v^D)\le [(1+x)(1+x^2)]^q-1 . \tag{5}
$$
The mixed section in the error term is essential. A trace bound on periodic sections alone does not supply it.

## The iteration

Let $g(x)=[(1+x)(1+x^2)]^2-1$. Suppose $p(n;\Sigma)\le x\le1/25$ for both transverse sides independently in $[2s,2n]$ and all types. Apply (5) with $q\le2$ to extend one side up to $4n$. This costs $g(x)$. For the second extension the first side may now be anywhere in $[2s,4n]$. Both the base terms and the needed rotated section with lengths $2n,v$ are covered by the first extension and permutation of axes. This costs $g(g(x))$ for the entire enlarged range.

The polynomial $g(g(x))$ has nonnegative coefficients and zero constant. Direct substitution at $1/25$ gives $3g(g(1/25))^2<1$ and $625g(g(1/25))^2<24$. Thus (3) at time $n$ gives an upper bound $24x^2$ at time $2n$. For
$$
 m=\frac{\log(1/(24\rho))}{s},\qquad n=2^k s,\qquad x_n=\frac{e^{-mn}}{24},
$$
induction starting with (2) yields
$$
 p(n;\Sigma)\le x_n\quad (2s\le d_1,d_2\le2n).
 \tag{6}
$$
For any fixed section of side lengths at least $2s$, take $n$ large enough in (6). Since $r_i^n\le R_n\le x_n$, every such physical excited eigenvalue is at most $e^{-m}$.

One further uniform estimate will be used. For each fixed $A\ge1$ and all sections with $2s\le d_i\le A t$,
$$
 R_t+B_t\le C_A e^{-mt} . \tag{7}
$$
Choose dyadic $n$ with $n\le t<2n$ for $t\ge s$. Extend from $2n$ to $At$ where needed by (5), twice, now using $q\le A$. For all sufficiently large $n$ the twice composed map has size at most a constant times $x_n$, by differentiability at zero, and each input is below one. Hence $R_n+B_n\le C_A x_n$. Use $r_i\le e^{-m}$ for the final $t-n$ steps. Only finitely many times and sections remain. Constants may depend on $G,b,s,\rho$.

## Finite certification in principle

For rational $b$ one may shift the exponent for a graph of $F$ faces by $-bNF$ and integrate Taylor polynomials for $\exp(-z)$, $0\le z\le2bNF$. The degree $k$ absolute remainder is at most $(2bNF)^{k+1}/(k+1)!$. Retain the known shift factors when forming ratios. The face counts add in the numerator of (1) to the count in the denominator. Moments are finite tensor integrals. On each link the Haar average of a tensor of fundamental and conjugate matrices is the orthogonal projection on the common kernel of the differentiated generators, by connectedness. A basis of the Lie algebra with rational real and imaginary entries suffices. Exact linear algebra therefore computes each coefficient. Positive denominators allow certification of strict inequalities with a margin. This gives a finite test in principle, without a practical cost claim. Continuity from $b=0$ gives examples for sufficiently small positive $b$ at fixed $s$. The weak-coupling regime requires a different input.
