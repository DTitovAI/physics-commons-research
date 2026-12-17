# Removing logarithms at the critical scale

This refines the two upper bounds of [circuits.md](circuits.md). Fix $\epsilon>0$ and take $L^\epsilon\le R\le L$. We prove that both constructions can use gate diameter $O_{N,\epsilon}(R)$. The two logarithmic losses are treated separately.

## 1. An earlier stop in the propagation polynomial

Use [proof.md](proof.md), (4)–(7), in both short evolutions of the [state construction](state.md), with $p\ge8$. Increase the fixed order $m$ until
$$
               m(\alpha-2D)-(p+1)D-\alpha > 2(N+D+2)/\epsilon .
$$
The Hamiltonians for these evolutions have range at most $R$. Instead of expanding to $J_R$, end the dyadic telescope at $J_{r_0}$ where $r_0$ is the largest dyadic at most $\sqrt R$. This does **not** remove the bare terms between $r_0$ and $R$ inside the retained Taylor directions. The omitted sum (7) is bounded in (1) by
$C(1+|t|)^M L^{-N-D-2}$. This remains sufficient for global operator accuracy after the filter integral and summation over at most $L^D$ sites. The onsite field in (14) may still be computed exactly, with its polynomial coefficient bound.

Retain the same time and shell cutoffs as before. The bare terms have diameter at most $R$, while the **shell widths** are now at most $C_{m,N}\sqrt R\log^2(2L)$ since only the short base evolutions expand them. At most $m+1$ supports join in one nonzero nested commutator. Their union thus has diameter at most $C_{m,N,\epsilon}R$. The projected operator still satisfies (1) with bounded constant after filtering, by the absolute estimates. In particular the generator chosen here has both range $\rho=C R$ and a bounded pair norm with one size weight. The operator-norm version in Theorem 2 has those two properties immediately after the original support cutoff.

## 2. A stronger weight for bounded-range evolutions

Fix $0<\beta<\alpha-D$ and use
$$
               \mu=\beta\log(1+\rho)/\rho .
$$
For $0\le r\le\rho$ concavity of the log gives $e^{\mu r}\le(1+r)^\beta$. Hence for either generator $B$ above,
$$
 \sup_x\sum_{Z\ni x}|Z| \|B_Z\| e^{\mu\operatorname{diam} Z/2}
 \le \sup_x\sum_y(1+d(x,y))^\beta
                  \sum_{Z\ni x,y}|Z|\|B_Z\| \le C.
$$
For the first inequality, for every $x\in Z$ there is $y\in Z$ with $2d(x,y)\ge\operatorname{diam}Z$. The last sum uses (1), and only decreases under term restriction. Repeat the commutator iteration of (6), inserting $e^{\mu\operatorname{diam} Z/2}$ at every step. A chain joining two sets has sum of diameters at least their distance. This yields an exponential $e^{C|t|-\mu d(X,Y)/2}$ with uniform $C$. In the slab construction now take width $\lceil C_*\rho\rceil$. The error is at most a polynomial in $L$ times $(1+\rho)^{-c\beta C_*}$ after allowing for the collar margins. Since $\rho\ge L^\epsilon$, a **constant** $C_*$ large enough gives $O(L^{-N})$.

## 3. Sufficiency for any diverging factor

Take $\epsilon=\kappa_*/2$ and fix $N=1$. If $b_L/L^{\kappa_*}\to\infty$, use the largest dyadic at most $\min(L,b_L/C_{\rm gate})$, where the fixed gate constant is that of the last two steps. For large $L$ this choice is at least $L^\epsilon$ and $R/L^{\kappa_*}\to\infty$. Thus (2) tends to zero because
$$
     \sqrt n R^{D/2-\alpha}
           \le (L^{\kappa_*}/R)^{\alpha-D/2}.
$$
The depth bound remains $3^D$. Together with the separated cubes this proves the claimed necessary and sufficient condition. If desired one can further cap $R$ at $L^{(1+\kappa_*)/2}$ to ensure sublinear gates.
