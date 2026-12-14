# A short unforced pulse from horizontal initial velocity on R³

Denote the Leray projector by $P$, with symbol $I-\xi\xi^t/|\xi|^2$ away from zero. All vector fields are real in physical space. Use unit viscosity, no forcing and divergence-free data. Write
$$
 Q(h)=-P\,\mathrm{div}(h\otimes h),\qquad
 \mathrm{div}(f\otimes g)_i=\partial_j(f_i g_j).
$$
Call a vector horizontal if its third component is identically zero. Spatial dependence on all three variables is allowed.

### Lemma 1. A prescribed finite sum of impulses

Take a fixed finite collection of horizontal solenoidal Schwartz fields $h_j$ with compact Fourier supports and distinct positive integers $m_j$. For $N$ large, use data
$$
 a_N=\sum_j 2 N m_j h_j(x)\cos(Nm_j x_3).
$$
These are exactly divergence-free. For $t_N=A\log N/N^2$ with a sufficiently large fixed $A$, the strong solution exists on $[0,t_N]$ and
$$
 u_N(t_N)\ \longrightarrow\ G=\sum_j Q(h_j)
                  \quad\text{in }L^2\cap\mathcal F L^1.                 \tag{1}
$$
Here $\mathcal F L^1$ is the norm $\|\widehat u\|_1$. There is also convergence in $H^s$ for $0\le s<1$. All assertions hold uniformly over a compact set of scalar multipliers on the fixed list. Constants can depend on the list, including its largest frequency. A diagonal choice is used when increasing the list.

### Proof

Use fast time $\tau=N^2t$, keeping physical spatial coordinates and velocity units. Denote the heat operator by $S(\tau)=\exp(\tau\Delta/N^2)$, and define
$$
 B(f,g)(\tau)=-N^{-2}\int_0^\tau S(\tau-s)P\,\mathrm{div}(f(s)\otimes g(s))\,ds.
$$
Use the norm $X_N$ given by the sum of $L^1_\xi$ and $L^2_\xi$ norms of $(1+|\xi|/N)^4\widehat f(\xi)$. The weight is submultiplicative. Young's inequality, the bounded projection symbol and the heat derivative estimate give
$$
 \|B(f,g)(\tau)\|_{X_N}\le {C\over N}\int_0^\tau
          { \|f(s)\|_{X_N}\|g(s)\|_{X_N}\over\sqrt{\tau-s}}\,ds.       \tag{2}
$$
For fields in a fixed union of balls of bounded radii around finitely many points $b N e_3$, $b$ an integer, the norm is uniformly comparable to the unweighted one. Products add the carrier indices and enlarge the fixed radii by addition. Below only explicitly constructed approximate terms are assigned such supports. The actual error is not spectrally truncated.

On output packets only, a horizontal derivative costs a constant and a general derivative costs $O(N)$. For nonzero index the semigroup gains $e^{-c\tau}$ and the third component of the projection of a horizontal vector has multiplier $O(1/N)$, since $|\xi_h|=O(1)$ there. For zero index all derivatives of fixed order on the packet are bounded. Constants in exponential bounds can decrease a finite number of times. Write $L=S a_N$. It is horizontal, $\|L\|\lesssim N e^{-c\tau}$, and in $X_N$
$$
 L(\tau)=\sum_{j,\pm} Nm_j e^{-m_j^2\tau}h_j e^{\pm iNm_jx_3}
                       + O(\tau e^{-c\tau}).                       \tag{3}
$$
Indeed on each ball $|\xi|^2/N^2=m_j^2+O(1/N)$. In what follows unmarked norms are $X_N$.

**Quadratic order.** Split $b=B(L,L)=b_0+b_H$ by zero versus nonzero output index. The differentiating vector is horizontal, so the divergence sees bounded frequencies only. Hence
$$
 \|b_0\|\lesssim1,\qquad
 \|b_H\|+N\|(b_H)_3\|\lesssim e^{-c\tau}.
$$
The bounds follow by convolution of decaying exponentials on nonzero indices. At zero index the only inputs are opposite carriers of the same $j$. By (3), their tensor before projection and differentiation, divided by $N^2$, is $2m_j^2 e^{-2m_j^2 s}h_j\otimes h_j$ summed over $j$, up to $O(N^{-1}(1+s)^2e^{-cs})$. Replacing the low heat kernel by the identity has integrated cost $O(\tau/N^2)$. Therefore
$$
 b_0(\tau)=\sum_j(1-e^{-2m_j^2\tau})Q(h_j)
                      +O(N^{-1}+\tau/N^2).                       \tag{4}
$$

**Return to the original waves.** Include explicitly $c=B(L,b_0)$. It has nonzero indices, because $b_0$ has zero index. A vertical derivative on the high output costs $N$ and $L$ supplies another $N$, so this term need not be small on the fast interval. Its input to $P$ is horizontal because the **first** factor is horizontal. Thus
$$
 \|c\|+N\|c_3\|\lesssim e^{-c_0\tau}                              \tag{5}
$$
for a positive $c_0$. In particular the newly generated component cannot keep returning with the same strength through this term. For $U=L+b+c$ define $\mathcal R=U-L-B(U,U)$. All remaining terms are small:
* $B(b+c,L)$ gains the horizontal derivative, and its norm is $O(N^{-1})$ by integrating $\|L\|$.
* In $B(L,b_H+c)$ the vertical components of the second factor gain $N^{-1}$ by the projection estimates, cancelling the derivative cost. This is again $O(N^{-1})$.
* $B(b+c,b+c)$ has bounded factors. By (2) it costs $O(\sqrt{\tau}/N)$.

In particular, up to $\tau_N=A\log N$, $\sup\|\mathcal R\|\lesssim (1+\sqrt{\log N})/N=:r_N$ up to a constant. Dropping the order-one term in (5) before estimating the residual would not give this conclusion.

**All orders.** Local existence in $C_\tau X_N$ follows by (2) for fixed $N$, with extension while the norm stays bounded. This controls $H^4$ for fixed $N$ and agrees with the classical strong solution. For $Y=\|u_N-U\|$ on a bootstrap interval $Y\le1$, (2) gives
$$
 Y(\tau)\le C r_N + C\int_0^\tau
 {e^{-c s}+N^{-1}\over\sqrt{\tau-s}}Y(s)\,ds.                    \tag{6}
$$
Constants are independent of $N$. On a fixed $[0,M]$ subdivide into finitely many intervals short enough to absorb the contribution of the last interval by a factor $1/2$; earlier pieces are bounded inductively using $\int_0^\tau(\tau-s)^{-1/2}ds=2\sqrt{\tau}$. This gives $C_M r_N$. On $[M,\tau_N]$ the earlier history costs at most $2C\sqrt M\,C_Mr_N$ times a fixed constant. The new convolution has sup norm at most $C'(e^{-cM}+N^{-1}\sqrt{\tau_N})$, using the integrable exponential for $\tau-s>1$ and the integrable singularity for $\tau-s\le1$. First choose $M$, then $N$, so this is below $1/2$. The bootstrap closes with $Y=O(r_N)$. Continuity and continuation give the asserted lifespan.

Take $A$ sufficiently large that the exponentially decaying terms in (3)–(5) are $O(N^{-2})$ at $\tau_N$. Equations (4) and (6) prove (1). Converting the $X_N$ error to $H^s$ costs at most $C N^s$ for $0\le s\le4$, proving the claimed range. All bounds used upper bounds for a fixed finite family and remain uniform if some multipliers vanish. This proves the lemma.
