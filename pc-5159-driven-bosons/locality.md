# Removing the intermediate hopping scales

Use the notation of [Particle moments](moments.md). All bounds concern finitely many sites, uniformly in their number. Fix a horizon $\tau$ with
$$
 B=1+\tau,\quad Z=\Omega/B\ge(\log\Omega)^{12},\quad
 m=\lfloor Z^{1/6}\rfloor,\quad
 Q=\lceil (m+10)\log\Omega\rceil .
$$
Take $\Omega$ sufficiently large at fixed parameters. Thus $Q\le C Z^{1/4}$, $s_Q\le R$, and $Q/(m+10)\to\infty$. We need only averaged moments. When individual-site estimates are used below they are specified explicitly.

## 1. A coarse bound in the full system

For any integer $k\ge1$, any site $a$ and time $t\ge0$,
$$
 \langle(1+n_a)^k\rangle_t^{1/k}\le C k^{d+2}(1+t)^d. \tag{7}
$$
For a proof fix $\ell=k(1+t)$, $w_j=e^{-\operatorname{dist}(a,j)/\ell}$ and $W=\sum_j w_j(1+n_j)$. The ratio of adjacent weights lies in $[e^{-1/\ell},e^{1/\ell}]$. In a hop the change of $W$ has magnitude at most $2w_j/\ell$ using either endpoint. The change of $W^k$ is bounded by $C(k/\ell) w_j W^{k-1}$ using either configuration, since $(1+2/\ell)^k\le e^2$. Bound the hopping amplitude by $1+n_i+n_j$ in either configuration and split off-diagonal density entries between their two diagonals. Summing the edges gives $|\partial_v\langle W^k\rangle_v|\le C(k/\ell)\langle W^k\rangle_v$. Now integrate to $t$ and use (1), Minkowski for the commuting numbers and $\sum w_j\le C\ell^d$. The proof also works with any of the attenuated hoppings. With $W$ replaced by the one-site powers summed over sites the same elementary estimate at $k=2$ gives
$$
 |\partial_v M_2(1;v)|\le C M_2(1;v) \tag{8}
$$
directly, using $|\Delta\sum(1+n_i)^2|\le C(1+n_i+n_j)$ on the moving edge.

## 2. One bounded observable, one common backward evolution

Let $P=\lceil\Omega^{3d+20}\rceil$. Write $\infty$ for the full system. Use the same initial state and compare **each** of $X=\infty,R$ with the dynamics at scale $P$. In particular no locality estimate with a generator of unbounded hopping is required. For a bounded one-site number function $O_a$, set
$$
 b_X(v)=\frac1L\sum_e\langle (K_{X,e}-K_{P,e})^2\rangle_{X,v}^{1/2}
$$
with both orientations in each Hermitian bond. The following estimate holds for all $0\le t\le\tau$:
$$
 \frac1L\sum_a|\langle O_a\rangle_{X,t}-\langle O_a\rangle_{P,t}|
 \le C\sup_a\|O_a\|\,t\,(1+P(1+t))^{d+2}
       \sup_{v\le t} b_X(v). \tag{9}
$$

To verify it, differentiate the expectation of the $P$-evolved observable from $t$ back to $v$ against the forward $X$ state at $v$. The resulting commutator on edge $e$ has the difference of the hoppings times $j(v)$. If $r=\operatorname{dist}(e,a)\ge1$, subtract the $P$ evolution restricted to distance $r-1$ from $a$ inside that commutator. This is allowed because the subtracted operator commutes with the bond. At $r=0$ subtract zero. Cauchy–Schwarz in the forward state bounds the result by $2|j(v)|\langle (K_{X,e}-K_{P,e})^2\rangle_{X,v}^{1/2}$ times the norm of the remaining observable.

Here are details of the locality estimate for that norm. On each site one may first restrict to $0,\ldots,N$ and use the product space, preserving the $N$ sector exactly. Remove $D$ in the interaction picture, which preserves supports and norms. Bonds at scale $P$ now have norm $\le C P$. For the commutator of an evolved observable supported initially on $Y$ with a fixed $B'$ on the boundary, the supremum divided by the input norm obeys
$$
 C_{B'}(Y,u)\le C_{B'}(Y,0)
   +2\sum_{e:e\cap Y\ne\varnothing}\int_0^u
       \|H_e(v)\| C_{B'}(e,v)\,dv .
$$
Indeed differentiate the commutator, using the evolution that adds time at the observable end, and use Jacobi to remove the commutator of the unknown with the evolved sum of terms meeting $Y$ by a unitary conjugation. Time dependence only changes the bond coefficients inside the integral. Starting from a site, there are at most $(2z)^l$ intersecting bond paths of length $l$. A path meeting a bond crossing the ball must have length at least $r-1$. The ordered integrals give $u^l/l!$. Bounding the path tail by inserting $e^{l-r+1}$ yields $C\|B'\|\exp(CPu-r)$. Duhamel across the boundary costs at most $C(1+r)^d P t$ times this bound for unit boundary observables. Thus the residual norm divided by $\|O_a\|$ is bounded by
$$
 \min\{2,C(1+r)^d(1+Pt)e^{CPt-r}\}.
$$
For fixed $e$ sum over $a$ by using 2 up to a sufficiently large multiple of $1+P(1+t)$ and the exponential tail beyond it. This yields (9), with slack in the polynomial. The argument uses no bound on the operator norm of the full hopping uniform in $N$.

## 3. Tail estimates and transfer

Write $A_P=C Q^{d+2} B^d$ for the bound in (7) at $k=Q$, $A_R=C Q^3 B$ for (5). The full to $P$ difference vanishes on inputs where both occupations are $\le P-1$. The $R$ to $P$ difference vanishes up to $R-1$. Squaring the norm of each partial shift separately bounds the difference squared in expectation by $C$ times the expectation of $(1+\max(n_i,n_j))^2$ restricted to the corresponding high inputs. By averaging and Jensen,
$$
 b_\infty \le C P(C A_P/P)^{Q/2},\qquad
 b_R \le C R(C A_R/R)^{Q/2}. \tag{10}
$$
In the second inequality the required moments are those of the **forward $R$ state**, which is the reason for the common larger backward scale. By $Q\le C Z^{1/4}$ the first ratio is $\le\Omega^{-1}$ and the second $\le Z^{-1/5}$ for sufficiently large frequency. These inequalities allow any fixed changes by constant factors to the chosen scales.

Apply (9) twice to $O_a=\min((n_a+s_k)^k,P^k)$, $2\le k\le m+4$. To restore the unbounded moments on the two outer evolutions, the omitted part is bounded in site average by $P^k(C A_X/P)^Q$ using (5) or (7), as appropriate ($A_\infty=A_P$). Here $s_k\le s_Q$, so the moment bound absorbs this shift. All norm and counting factors in (9)–(10) together are at most $\exp[C_d(m+10)\log\Omega]$. The tail costs at least $Q\log Z/10$ in the negative exponent, which dominates them. In particular, uniformly in $t\le\tau$,
$$
 |M_k(s_k;t,\infty)-M_k(s_k;t,R)|\le \exp(-Q). \tag{11}
$$
The same argument applies to shift 1. The desired full moment estimate follows by (6), including time zero. With $E=1+\sup_{v\le\tau} M_2(1;v,\infty)$,
$$
 \frac1L\sum_i\langle (n_i+s_k)^k\rangle_t
 \le (C k^3)^k B^{k-2} E,\qquad 2\le k\le m+4. \tag{12}
$$
This is an inequality with the unknown second moment on the right. The energy argument in [the main proof](proof.md) absorbs it. None of $P,R,N$ is a retained on-site cutoff.
