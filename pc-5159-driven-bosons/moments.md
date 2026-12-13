# Particle moments in a canonical sector

Throughout, $L$ counts sites. The graph is a finite rectangular box of the cubic lattice of fixed dimension $d$, with open or periodic bonds and degree bounded by $z$. Bounded bond multiplicities are harmless. Write $D=U\sum n_i(n_i-1)/2$, $K=\sum_{i\sim j} b_i^\dagger b_j$ with both orientations, $H_0=D-J_0K$, $U>0$. The initial state is proportional to $e^{-\beta H_0}$ on $\sum n_i=N\le\rho L$, $\beta>0$. Constants denoted by $C$ may increase, depending only on $d,z,\rho,\beta,U,J_0,|\delta J|$. All fixed-number calculations are finite dimensional. Identities with individual raising and lowering operators are computed on the finite-particle core before restriction.

## 1. A canonical equilibrium estimate at every fixed positive temperature

For integers $p\ge1$,
$$
  \max_i \langle(1+n_i)^p\rangle_0^{1/p}\le C p^2. \tag{1}
$$
Here is a direct argument using transfers that stay within the sector. In the energy basis, with Gibbs weights $w_l$, the inequality $x\log(x/y)\ge x-y$ applied to $w_l,w_k$ gives
$$
 \beta\langle A^\dagger[H_0,A]\rangle_0
 =\sum_{k,l}|A_{kl}|^2 w_l\log(w_l/w_k)
 \ge\langle A^\dagger A-AA^\dagger\rangle_0.
$$
Let $m=\lceil 4\rho+1\rceil$, $S|h\rangle=|h+1\rangle$, $P_j=1_{n_j\le m}$, $Y_j=S_j^pP_j$. For fixed $i$ and every $j\ne i$ use $A_j=Y_j b_i^p$. Denote the falling factorial by $(n)_p$. Directly,
$$
 A_j^\dagger[D,A_j]= Up(n_j-n_i+p)P_j(n_i)_p,\qquad
 A_j A_j^\dagger\le(n_i+p)^p.
$$
For $L\ge 2$, at least $L/4$ sites other than $i$ have $n_j\le m$ in every configuration, by the number constraint. A single site is trivial.

Put $G_p=\max_k\langle(n_k+p)^p\rangle_0$. The squared Gibbs Hilbert–Schmidt norm $\|B\|_0^2=\langle B^\dagger B\rangle_0$ of $A_j$ is at most $G_p$. For $[K,A_j]$ use the product rule:
* $Y_j[K,b_i^p]=-pY_j\sum_{k\sim i} b_k b_i^{p-1}$. Each product without $p$ has squared norm at most $G_p$ by the contraction property and the pointwise weighted arithmetic–geometric mean inequality.
* $[K,Y_j] b_i^p$ is a sum of at most $2z$ terms. The commutator at $j$ with a single field has operator norm $\le 2\sqrt{m+p+1}$ by the shift formula. Its neighbor field acts after $b_i^p$. For a neighbor $k$ the squared norm of that field times $b_i^p$ is bounded by $\langle(n_i+p)^p(n_k+1)\rangle_0$, also for $k=i$. In the sum over $j$ the neighbor factors sum to at most $z(N+L)$ pointwise.

Hence $\sum_{j\ne i}\|[K,A_j]\|_0^2\le C L p^2 G_p$. Cauchy–Schwarz in the sum of inner products bounds the total hopping contribution by $C LpG_p$. The Gibbs inequality, after division by $UpL/4$, now yields
$$
 \langle n_i(n_i)_p\rangle_0\le C(p+1)G_p.
$$
For $n\ge2p^2$, $(n)_p\ge n^p/2$ by the product bound $1-\sum_{j=0}^{p-1} j/n$, and $(n+p)^p\le e n^p$. Consequently $a_p=\max_i\langle n_i^p\rangle_0$ satisfies
$$
 a_{p+1}\le C(p+1)\{a_p+(3p^2)^p\}+(2p^2)^{p+1}.
$$
The recurrence starts at $a_1$ without assuming a uniform one-site mean: $a_1\le\sqrt{a_2}$ and the $p=1$ inequality bound both. Induction gives $a_p\le(C_*p^2)^p$ for sufficiently large fixed $C_*$, proving (1).

## 2. A driven moment with a local correction

Use $j(t)=J_0+\delta J\cos(\Omega t)=\sum_{\ell=0,\pm1} j_\ell e^{i\ell\Omega t}$. For an intermediate comparison only, let
$$
 B_i=b_i\,h(n_i/R),\qquad K_R=\sum_{i\sim j} B_i^\dagger B_j,\qquad
 h(v)=\max(0,\min(1,2-v)).
$$
The initial state is always the original one, including its tails. The comparison Hamiltonian is $D-j(t)K_R$. Choose $R=\lfloor\Omega/[32(1+U)]\rfloor\ge 4$. One may decrease this scale within a fixed factor. Unlike a projection with a discontinuous edge, these coefficients give $\|[B_i,B_i^\dagger]\|\le 6$ by taking the difference of $a h(a/R)^2$ at successive integers.

Fix $p\ge 3$, $s=s_p=a p^3$ with a sufficiently large **constant** $a$, and $s\le R$. Define $f(x)=(x+s)^p$, $g(x)=f(x+1)-f(x)$ and $F=\sum_i f(n_i)$. In a hop from $j$ to $i$, write $x=n_i$, $y=n_j-1$ on the input. The energy and moment changes are $u=U(x-y)$ and $g(x)-g(y)=u\,D_p(x,y)$. The diagonal extension is fixed by
$$
 D_p(x,y)=\frac1U\int_0^1\int_0^1 f''(y+v(x-y)+w)\,dw\,dv .
$$
Define the Hermitian correction $C_p(t)$ by multiplying each oriented hopping matrix element of $K_R$ by
$$
 c_t(x,y)=-D_p(x,y)\left[J_0+
 \sum_{\ell=\pm1} j_\ell e^{i\ell\Omega t}\frac{u}{u+\ell\Omega}\right]. \tag{2}
$$
Use the continuous static term even at zero energy difference. Only active edges of occupation space matter. On their support $|u|\le\Omega/4$. One can extend the scalar formula by clamping $u$ in the square bracket to $[-\Omega/2,\Omega/2]$. Reversing a hop conjugates its multiplier. The elementary identity $(\partial_t+i u)c_t=-i j(t)(g(x)-g(y))$ cancels the direct change of $F$, giving
$$
 \frac{d}{dt}\langle F+C_p(t)\rangle_R=-i j(t)\langle[K_R,C_p(t)]\rangle_R. \tag{3}
$$
No isolation of the degenerate spectrum is involved.

### Uniform bounds including the transition layer of the cutoff

For any state write $M_k(s)=L^{-1}\sum_i\langle(n_i+s)^k\rangle$. Then
$$
 L^{-1}|\langle C_p\rangle|\le C p^2 M_{p-1}(s),\qquad
 L^{-1}|\langle[K_R,C_p]\rangle|\le C p^3 M_{p-1}(s). \tag{4}
$$
Here and below $C$ can be taken independent of $a\ge1$. To see this, write each corrected hop as $B_i^\dagger B_j$ times its input multiplier on the right, using $y=(n_j-1)_+$ at the empty boundary. Let $X$ be $s$ plus the largest occupation on the participating sites. The size of the multiplier is at most $C p^2 X^{p-2}$. A unit hop changes it by at most $C p^3 X^{p-3}$ on paths where both fields of the corrected edge are active, or within two units of activity at those two sites. Indeed the divided difference uses $f'''$ for the first difference. Differencing the frequency factor costs $C/\Omega$, and the maximum restricted to the two corrected sites plus $s$ is then $\le C\Omega$. Extra sites need not satisfy this last bound. Fixed shifts by up to six units cost at most $e^{6p/s}$. When either corrected site is farther above the cutoff the applicable two-hop product vanishes.

In $[A,Bc]=[A,B]c+B[A,c]$ for two bare hops, $[A,B]$ has entries bounded by $C X$ by the one-site commutator bound. The two-hop term costs $C X^2$ times the above unit difference. Disjoint edges commute. Each oriented path is a partial shift with at most one output per input and vice versa. For a positive density matrix use $|\rho_{mn}|\le(\rho_{mm}+\rho_{nn})/2$ and the fixed-shift estimate at both ends. Summing the powers of the maximum over overlapping bonds costs at most a constant times the sum of one-site powers. This proves (4), including cases of zero occupations and adjacent active sites.

Choose $a$ so the first bound in (4) is at most $M_p(s)/2$. By (3), (4) and $M_{p-1}\le M_p^{1-1/p}$, the $p$th root of $L^{-1}\langle F+C_p\rangle_R$ has upper derivative at most $C p^2$. Together with (1) this gives
$$
 M_p(s_p;t,R)^{1/p}\le C p^3(1+t). \tag{5}
$$
For use after the comparison, there is a sharper form. Put $E_R=1+\sup_{0\le v\le t}M_2(1;v,R)$. Then
$$
 M_p(s_p;t,R)\le (C p^3)^p E_R (1+t)^{p-2}. \tag{6}
$$
In fact integrate (3) and use $M_{p-1}(s_p)\le e^3 M_{p-1}(s_{p-1})$ for $p\ge3$. The base $M_2(s_2)\le s_2^2 E_R$ is fixed. At the induction step the integral costs at most $C p^3 (C_* (p-1)^3)^{p-1}(1+t)^{p-2}/(p-2)$ times $E_R$. Increase $C_*$ once to cover both this term and the initial value. Only (5) is required to remove the auxiliary dynamics.
