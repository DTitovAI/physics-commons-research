# PC-10067 · Comparison with general quantifier elimination

**Partial result.** [Ahiable, Kothakonda and Winter, Theorems 3.6 and 4.2](https://arxiv.org/abs/2608.03390) already imply a quantifier-free spectral description. Here are bounds for two ways of producing one. Both start from the same reduced witness formula in [§§3–4](proof.md). Neither count is a measured output size.

## Common input

Take $3\le m\le n$, $N=mn$ and a promised decreasingly ordered probability list $\lambda$ with ties allowed. Failure of absolute separability is equivalent to

$$
\exists Z\in\mathbb R^r\ \forall t\in\mathbb R^p\quad
b(Z)>0\ \wedge\ h_\lambda(Z)>0\ \wedge\ \Delta(Z)\ne0\ \wedge\ F(Z,t)\ge0 .
$$

Here $r=N^2-1$, $p=2m-1$, $t=(x,y)$ and $\ell=N$ variables are free. The open set of strictly detecting witnesses allows the discriminant restriction even for a repeated input spectrum. The Cayley numerator $W_0$ has degree at most $2N+1$ in $Z$. The discriminant is homogeneous of degree $n(n-1)$ in the entries of the compression at zero. Each entry in the shifted determinant has joint degree at most $2N+3$. Thus $s=4$ input polynomials suffice, with total degree at most

$$
D=\max\{2,n(n-1)(2N+1),n(2N+3)\}.
$$

## Two bounds

| Method | Upper bound on output polynomial count | Total degree in $\lambda$ |
|---|---|---|
| Basu–Pollack–Roy on this formula | $4^{(r+1)(p+1)(\ell+2)}D^{O(rp\ell)}=N^{O(mN^3)}$ | $D^{O(rp)}=N^{O(mN^2)}$ |
| Coefficient tables (2)–(8) | $KQ^2(M+1)(MB_o+1)=N^{O(mN^2)}$ | $M(3+2B_o)=N^{O(mN^2)}$ |

The first row follows by multiplying the three bounds for $I$, $\max J_i$ and $\max N_{ij}$ in [Basu, *Algorithms in Real Algebraic Geometry*, Theorem 2.27](https://arxiv.org/pdf/1409.1534#page=16). This counts occurrences in the expanded Boolean formula, so also bounds the number of distinct polynomials. The second row counts coefficient positions before reuse, with a separate decoder. Expanding that decoder into a Boolean formula could repeat many tests. These upper bounds alone establish no strict improvement in the number of distinct polynomials, bit cost or running time.

## Derivation of the table count

For a table with $q$ reduced variables, defining polynomial $H$, exponent $d$ and weight $g$, the matrix order is $T=d^q$. A trace entry reduces $g$ times at most three basis monomials. Each replacement decreases total degree in the reduced variables by at least one. Set $B=\deg_{\rm red}g+3q(d-1)$. Each path has at most $B$ replacements, introducing at most $B$ inverse powers of the perturbation. Hence at most $(T+1)(TB+1)$ coefficient positions suffice for the characteristic polynomial. Each has parameter degree at most $T(\deg_{\rm par}g+B\deg_{\rm par}H)$.

For the two inner weights use $L=(2n+1)^p$, $B_i=4n+6pn$ and $f=n(2N+1)$. With $K$ the actual factor count in (5) and $A=\deg_Z R$ before specialization,

$$
K\le3+2(L+1)(LB_i+1),\qquad
A\le K\max\{2,n(n-1)(2N+1),L(2+B_i)f\}.
$$

The outer exponent is $d_o=2A+1$ and $M=d_o^r$. The weights in (7) have degree at most $3A$ in $Z$ and three in $\lambda$. The objective $-R^2$ has degree at most two in $\lambda$. Thus $B_o=3A+3r(d_o-1)$ suffices. The $K$ prefix lengths and $Q^2$ masks per length, with $2KM<Q\le4KM$, give the second row.

## What the construction supplies

The shared reduction eliminates unitary equations and tests generic compressions with one shifted determinant. After this reduction, (2)–(8) specify the coefficient positions, handle zeros using signs of Laurent coefficients, and prescribe $KQ^2$ prefix queries. The direct character inversion in §5 enumerates $2^K$ parity masks. The rounding error is below $1/2$ by (8). Separately, (9) gives linear spectral cuts with an explicit uncertainty interval. They can leave a boundary input undecided.

Even for $m=n=3$, $L=16807$ and $r=80$. The ball and loss factors alone imply $A\ge3$, so the prescribed outer matrix order is at least $7^{80}>10^{67}$. This is a limitation of these tables. It gives no lower bound on other algorithms. A usable explicit criterion for two qutrits remains open here.
