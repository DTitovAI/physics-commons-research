# Initial diagnostic for the adjacent frequencies

This elementary calculation motivated [the moving frame](frame.md). It can be read independently. On the probability three-torus let $u_0=(\delta\cos(y-(N+1)z),\cos(x+Nz),0)$ with $N\ge1$, $0<\delta\le1$, $\nu=\kappa/N^2$, $1\le\kappa\le4$. Set $t_N=1/(128\sqrt N)$. Every unforced Leray–Hopf solution satisfies
$$
 t_N^{-1}\int_0^{t_N}\|u_3(s)\|_2\,ds>\delta/(3072\sqrt N).
$$
Consequently the norm of $Nu_3$ used for exactly repeating data cannot stay uniformly bounded on a fixed initial interval here, even when $\delta=N^{-1/4}$. This is compatible with [issue 673](https://github.com/OpenRSI-Foundation/physics-commons/issues/673) since the added frequency violates the previous hypothesis.

Put $v=e^{\nu t\Delta}u_0$, $A=\int_0^{t_N}\|u_3\|_2$, $D=\sup_{[0,t_N]}\|u-v\|_2$. The energy inequality, the heat energy equality and testing with $v$ give
$$
 D^2/2\le D(\delta t_N+Dt_N+3NA).
$$
Indeed the difference is driven by $-(u\cdot\nabla)v$. The horizontal derivative of $v$ has operator norm at most one, its vertical derivative has norm at most $3N$, and $|(v\cdot\nabla)v|\le\delta$ by $\cos^2 a\sin^2 b+\cos^2 b\sin^2 a\le1$. If $A\le\delta t_N^2/24$, then $D/\delta\le(2t_N+Nt_N^2/4)/(1-2t_N)\le1025/64512<1/60$.

Set $m=(1,1,-1)$ and $p=P_m e_3=(1,1,2)/3$. The vertical sine amplitude $B=2\langle u_3,\sin(m\cdot X)\rangle$ equals $2\langle u,p\sin(m\cdot X)\rangle$ and satisfies
$$
 B'+3\nu B=G(u),\qquad G(u)=2\int(m\cdot u)(p\cdot u)\cos(m\cdot X)\,dX,\qquad B(0)=0 .
$$
The two-phase integral gives $G(v)=\delta e^{-\nu(2N^2+2N+3)s}/3>\delta/4$ on this interval. Since both velocity norms are at most one, $|G(u)-G(v)|\le4\sqrt2 D<\delta/10$. Thus $B(s)\ge(1-12t_N)(3\delta/20)s>\delta s/8$ for $s>0$. But $|B|\le\sqrt2\|u_3\|_2$, contradicting the assumed bound on $A$. The unconditional conclusion from this argument concerns the full vertical norm over a shrinking window. [Section 5](sharp.md) reaches a specific mode at fixed times.
