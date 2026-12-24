# 6. The spectral measure at a moving scale

## 6.1. A positive-energy window and the mass upper bound

Use the original time direction and a fixed spatial 12 square. In each state of section 1, centered in that state, site and link positivity give
$$
 C_b(t)=\int_{[0,1]}\lambda^t\,d\nu_\beta(\lambda).
$$
Indeed apply the spectral theorem to the slice vector $P-\mathbb E P$ in section 1. Its moments equal the physical correlations since the observable is gauge invariant. Write $\rho_\beta$ for the pushforward by $E=-\log\lambda$, with $\lambda=0$ assigned energy $+\infty$. At finite energy zero there can in principle be stationary weight. Put $D=3/(2\pi^4)$ and $N=\lfloor\beta^{1/7}\rfloor$.

Take any integer sequence $n\to\infty$ with $n/N\to0$. For every $0\le u<v<\infty$ the following holds uniformly over the state choices:
$$
   \boxed{\displaystyle
         n^8\beta^2\rho_\beta([u/n,v/n])
                 \longrightarrow D\,\frac{v^8-u^8}{8!}.} \tag{22}
$$
Push $n^8\beta^2\lambda^n\,d\nu_\beta(\lambda)$ to $x=\lambda^n\in[0,1]$. By (21) its moment of each fixed degree $k\ge0$ tends to $D/(k+1)^8$. These are the moments of the pushforward of $D s^7 e^{-s}\,ds/7!$ by $x=e^{-s}$. The zeroth moment bounds the totals, and polynomial approximation yields weak convergence. Restrict to $[e^{-v},e^{-u}]$ and integrate $1/x$, bounded there, using the absence of limiting endpoint atoms. This proves (22), including $u=0$. The tilted measures avoid assuming a bound on the full rescaled total mass.

In particular for every **fixed** pair $0<u<v<\infty$, there exist $n_0,B,c,C>0$ depending on the pair such that for every $n\ge n_0$ and $\beta\ge B n^7$,
$$
 c n^{-8} \le \beta^2 \rho_\beta([u/n,v/n]) \le C n^{-8}. \tag{23}
$$
Otherwise failures of, for example, bounds by half and twice the positive limit could be chosen with $n\ge j$, $\beta\ge j n^7$ along a sequence $j\to\infty$, contradicting (22). No vanishing relative error is claimed when $\beta/n^7$ is just a large fixed constant.

Use $u=1,v=2$ and $n=\lfloor(\beta/B)^{1/7}\rfloor$. At each sufficiently large **fixed** $\beta$ the measure charges a strictly positive finite energy interval. Thus $C_b(t)>0$ at each finite lag. The upper support endpoint $\lambda_*$ is positive. The root limit of the moments equals $\lambda_*$ by bounding above by total mass times $\lambda_*^t$ and below by the positive mass of any left neighborhood times its lower endpoint to power $t$. Consequently
$$
           0\le m_P(b)=-\log\lambda_*\le 2/n=O(\beta^{-1/7}). \tag{24}
$$
This takes the long-time limit at each coupling first. Equivalently the extended correlation length is at least $c\beta^{1/7}$, interpreting zero mass as infinite length. The argument makes no eigenvalue assumption.

An independent check of the exponent uses (21) at $t$ and $2t$ with $t=\lfloor c_0 N\rfloor$ for sufficiently small fixed $c_0$. The ratio $C_b(2t)/C_b(t)$ is bounded below by a positive constant and above by $\lambda_*^t$, again giving (24). That ratio alone would give less information on the location of positive-energy weight than (22)–(23).

## 6.2. Two further controls

At $t=N$, (21) also gives, for each fixed $v>0$,
$$
 \beta^2\rho_\beta([0,v/N])\le e^v\beta^2 C_b(N)=O_v(N^{-8}).
$$
This includes any stationary component. It controls its size, not its absence.

For the one-face expectation take $L=N$ in (16). The deterministic part per color before division by two is
$$
 2(dg)_p-\|dg\|_{\ell^2}^2
   =\|\Pi\delta_p\|_{\ell^2}^2-\|\Pi(\tau_y\phi_N e^{ij})\|_{\ell^2}^2
   =\tfrac12+O(N^{-4}).
$$
Use $dg=\Pi(\delta_p-\tau_y\phi_N e^{ij})$, the orthogonal projection identity and coordinate symmetry of the Fourier integral at zero. The shell term and error in (16) are also $O(N^{-4})$. Thus in each state and orientation
$$
               \beta\,\mathbb E(1-P_p)=3/4+O(\beta^{-4/7}). \tag{25}
$$

## 6.3. Endpoint still open

To complete the decay assertion one must exclude support arbitrarily close to energy zero at fixed large $\beta$. For example it would suffice to prove an eventual bound $C_b(t+1)\le q_b C_b(t)$ with a fixed $q_b<1$ for each such $\beta$. The ratio increases to $\lambda_*$ by Cauchy–Schwarz and the root limit. Our window estimates leave the possibility $\lambda_*=1$. This is a partial result on the fixed-plaquette problem. It does not select an extremal periodic subsequence, establish the stronger scaling in YM-C12, or settle a continuum mass gap.
