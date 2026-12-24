# Why the literal inner limit can require a change of columns

This example is a finite-dimensional transfer test of the hypotheses in [§1](proof.md). It is not a model of continuum Yang–Mills theory.

Let $L_k=k\log 2$, $a=(\log 2)/N$, $M=kN$, with $k\ge4$. One visible two-level system has energies 0 and 1. A second factor has states indexed by $0,\ldots,m$, where $m=k+16$. Put
$$
 \rho=2^{-3k},\quad d=\rho\,2^{-3m},\quad w_0=1-\rho,\quad
 x_j=j+1\quad (1\le j\le m).
$$
For even $N$ set $x_0=1$ and $w_j=\rho/m$ for $j>0$. For odd $N$ set $x_0=1+d$ and use
$$
 w_j=\rho/m+(1-\rho)[P_j(1)-P_j(1+d)],\qquad
 P_j(x)=\prod_{1\le l\le m,\ l\ne j}\frac{x-x_l}{x_j-x_l}.
$$
These are probabilities. Indeed $|P_j(1)|=\binom mj\le2^m$, and $P_j(1+d)/P_j(1)=\prod_{l\ne j}(1-d/l)$ differs from one by at most $md$. Thus each correction has modulus below $\rho/(2m)$. Polynomial interpolation shows that $\sum_j w_j x_j^r$ is independent of parity for every integer $0\le r\le m-1$, including normalization. The moments of each fixed order tend to one as $k$ grows, since the entire tail has mass $\rho$ and the largest node is $m+1$.

Assign spectator energy $L_k^{-1}\log(w_0/w_j)$ to index $j$. Its normalized thermal probabilities are precisely the $w_j$. Take the sum Hamiltonian and the zero-width slab
$$
 A= |1\rangle\langle0|\otimes \operatorname{diag}(x_j).
$$
Every periodic trace with at most $m-1$ insertions of $A$ or $A^*$ factors into the visible trace times one of the matched moments. The visible factor has a mesh limit for every fixed collection of physical gaps. The bounds on the separated moments hold, and the scalar $C$ tends to one by the product law and $\sum_{j>0}w_j^{1/3}\le m^{2/3}\rho^{1/3}$. Also $q\to0$. The target is the visible vacuum complement with vector $|1\rangle/2$ when $b=\log 2$.

But the prescribed ground column has norm squared $x_0^2/4$, alternating between two distinct values for every fixed $k$. Its literal inner limit does not exist. Dividing the column by $x_0$ gives the exact squared norm $1/4$ and all the desired time pairings in the limit. The change costs at most $d/2$ in norm. The moment agreement holds for any fixed order on its own tail of volumes. No claim is made that infinitely many moments agree at a given $k$.

The exact rational part of [the check](test_repair.py) compares the moments before converting any quantities to floating point. This matters because $d$ is far below typical double-precision resolution. A second test uses two labels whose dominant directions differ between two realizations. It tests the polar correction in a noncommuting example and the loss of rank under a threshold.
