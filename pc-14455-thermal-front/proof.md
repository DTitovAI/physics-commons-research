# A comparison theorem for the finite-temperature leading edge

Denis Titov · Independent researcher · [PC-14455](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14455)

## 1. Result and hypotheses

Fix $0<\beta<\infty$. Take a spin lattice with finite-dimensional sites, bounded finite-range interactions $H=\sum_Z h_Z$, $|Z|\le b$ and $\sup_i\sum_{Z\ni i}\|h_Z\|\le J$ uniformly. Take Hermitian $W,V_x$ of norm at most one and uniformly bounded support size, also of bounded support diameter in the chain statement. All estimates are uniform in real time, distance and finite volume. Use the chosen thermodynamic limits of the thermal correlations **first**, along the same volumes and boundary conditions. If needed, take a common limit point. There is no assertion of uniqueness of the thermal phase.

Write $A=[W(t),V_x]$, $\rho=e^{-\beta H}/Z_\beta$, and
$$
 C_a=\mathrm{Tr}(\rho^a A^\dagger\rho^{1-a}A),\qquad
 U=C_1,\quad S=C_{1/2},\qquad L_a=-\log(C_a/4).
$$
In any dimension the $C_a$, $0\le a\le1$, have the same vanishing sequences, and the same boundary between zero and strictly positive exponential decay rates whenever that boundary exists. Power-law onsets of the rates have the same exponent when defined. In one dimension, uniformly as $L=L_1\to\infty$ through nonzero signals,
$$
       L\le L_a\le L+O_{\beta,H,W,V}(L/\log L).                 \tag{1}
$$
In particular in a bounded finite-range spin chain all leading logarithmic laws, including their leading coefficients, coincide for these positive probes. This limits the extrapolation of contour-dependent finite-time fits. It gives no universal numerical value of the speed or exponent. The regulated four-point function requires an additional comparison in Section 4 and [a separate ray analysis](front.md).

## 2. Positive transition weights

In the energy basis put $\nu=E_j-E_i$ and assign mass $\rho_i |A_{ji}|^2/4$ to each transition. This positive measure $\mu$ has mass $U/4$ and
$$
 C_a/4=\int e^{-(1-a)\beta\nu}\,d\mu .
$$
Since $A^\dagger=-A$, interchanging the two indices proves $C_{1-a}=C_a$. Log convexity gives $S\le C_a\le U\le4$. For $s>0$,
$$
 M(s)=\int e^{s\nu}\,d\mu=\tfrac14\mathrm{Tr}(\rho B_s^\dagger B_s),\qquad
 B_s=e^{sH/2} A e^{-sH/2}.
$$
Set $\theta=s/(s+\beta/2)$. Hölder on the two integrands $e^{-\beta\nu/2}$ and $e^{s\nu}$ gives
$$
       U/4\le(S/4)^\theta M(s)^{1-\theta}.                    \tag{2}
$$
The key estimate is uniform in the real time at which the commutator is small. Conjugate the **factors** separately. Real evolution commutes with this conjugation and preserves the norm. Hence
$$
 M(s)\le
 \|e^{sH/2} W e^{-sH/2}\|^2
 \|e^{sH/2} V_x e^{-sH/2}\|^2 .                               \tag{3}
$$
There is no volume or light-cone size in the supports on the right.

For an initial observable $O$ supported on $m$ sites the commutator expansion gives
$$
 \|\mathrm{ad}_H^n O\|\le\|O\|(2J)^n
         \prod_{\ell=0}^{n-1}(m+b\ell).
$$
Only terms touching the union built so far contribute, and the total norm of eligible interaction terms is bounded by $J$ times its size. The exponential series for the conjugation at $s/2$ is therefore bounded by $(1-Jbs)^{-m/b}$ at $0<s<1/(Jb)$ for unit norm. Pick any such $s$ and denote the resulting bound on $M(s)$ by $D_s\ge1$. In the thermodynamic limit,
$$
       L\le L_a\le L_{1/2}\le L+\frac{\beta}{2s}(L+\log D_s).
                                                                    \tag{4}
$$
Equivalently $(U/4)^{1+\beta/(2s)}D_s^{-\beta/(2s)}\le S/4\le C_a/4\le U/4$, so simultaneous zeros and the passage to limits are unambiguous. For $J=0$ the equality of all squares is immediate.

For example define rate by $I_a(v)=\lim_{t\to\infty} L_a(\lfloor vt\rfloor,t)/t$. Under (4) the corresponding liminf and limsup are bounded between those for $U$ and $(1+\beta/(2s))$ times those for $U$. Their zero sets coincide. This also compares any two $a$ even if the limit for $U$ is unavailable. A front defined by the onset of exponential decay is therefore common. The same holds for a speed defined by uniform vanishing beyond a cone. This does not fix the positions of finite-height contours. If $I_1(v)\asymp(v-v_B)^{1+p}$ just ahead, the same two-sided order holds for the other rates. Here and below $x$ denotes a site along the chosen direction.

## 3. The stronger one-dimensional statement

Block a chain so that interactions touch at most two adjacent blocks. Enlarge $J$ to bound the incident strength on a block. Initially enclose $O$ in $m$ consecutive blocks. Each new nested commutator either stays in the current interval or expands it by one at one of the two ends. With $j$ expansions so far the total norm cost is at most $2J(m+j)$ for an internal step and $4J$ for an expansion. On a ring count expansions only until the interval fills the ring. Bounding histories by their exponential generating functions at $z\ge0$, the majorants solve
$$
 f_j'=2J(m+j) f_j+4J f_{j-1},\quad f_{-1}=0,\quad f_j(0)=\mathbf1_{j=0}.
$$
Indeed these recurrences apply coefficient by coefficient after the last commutator. Substitution gives $f_j=e^{2Jmz}[2(e^{2Jz}-1)]^j/j!$. Summing proves the usual entire imaginary-time bound
$$
      \|e^{zH} O e^{-zH}\|\le \exp(2Jmz+2(e^{2Jz}-1)).
$$
See [Bouch](https://arxiv.org/abs/1011.1875) and [Avdoshkin and Dymarsky](https://arxiv.org/abs/1911.09672) for the locality and growth method. Thus in (4) we may use **every** $s>0$ with
$$
      \log D_s=2Js(m_W+m_V)+8(e^{Js}-1).
$$
Choose $s=(\log L)/(2J)$ for large $L$. This proves (1) after the volume limit, since (4) holds for every fixed $s$ there. In particular if one probe has
$$
       -\log(C_a/4)\sim a_\beta (x-v_B(\beta)t)^{1+p}/t^p
$$
along a sequence on which the right side diverges, then all do. No approximation to a large system at fixed bond dimension enters the argument. Constants deteriorate as temperature decreases. The assertion need not hold in a joint low-temperature, large-local-dimension or growing-interaction-range limit.

## 4. What the symmetrically regulated four-point function measures

Write $y=\rho^{1/4}$, $X=W(t)V_x$ and suppress $x$. Put
$$
 \begin{aligned}
 F(t)&=\mathrm{Tr}(y W(t)y V_x y W(t)y V_x),\\
 N(t)&=\mathrm{Tr}(\sqrt\rho X^\dagger\sqrt\rho X),\\
 F_d&=\mathrm{Tr}(\sqrt\rho W\sqrt\rho W)\,
              \mathrm{Tr}(\sqrt\rho V_x\sqrt\rho V_x),\\
 c&=2\pi/\beta,\qquad K(u)=(c/\pi)\,\mathrm{sech}(cu).
 \end{aligned}
$$
The exact decomposition is
$$
 F_d-F=\mathcal H+K*(F_d-N),\qquad
 \mathcal H=K*N-F=\tfrac12 K*S\ge0.                           \tag{5}
$$
Convolution is in real time at fixed site. For a direct proof, $F(t)$ is real by cyclicity. At $t\pm i\beta/4$ insert the factors $y^{\pm1}$ from imaginary evolution. The two values are $\mathrm{Tr}(\sqrt\rho X\sqrt\rho X)$ and its conjugate. Expanding $S$ gives their average $N-S/2$ since $X$ and $X^\dagger$ have equal split norms. In finite volume $F$ is a finite Fourier sum. Taking the boundary average multiplies each frequency by $\cosh(\beta\omega/4)$, whose inverse is the Fourier transform of $K$. This proves (5), a form of the thermal convolution in [Pappalardi, Foini and Kurchan](https://arxiv.org/abs/2110.03497). The real-time quantities are uniformly bounded by Schatten Hölder, so dominated convergence suffices in the thermodynamic limit.

The positive part obeys
$$
   |\partial_t\mathcal H|\le c\mathcal H,\qquad
   e^{-c|u|}\mathcal H(t)\le\mathcal H(t+u)\le e^{c|u|}\mathcal H(t)
                                                                    \tag{6}
$$
because $|K'|\le cK$. This bound needs no large factorization parameter. It does **not** apply unconditionally to the signed left side of (5). If the background $K*(F_d-N)$ is $o(\mathcal H)$ in a region, then the usual deviation has the same leading size there. Control of its derivative as well is needed for an instantaneous growth comparison. The [Maldacena–Shenker–Stanford bound](https://arxiv.org/abs/1503.01409) for ordinary factorized correlators has its own hypotheses and error scale.

Along any sequence, $\mathcal H(x,t)\to0$ iff $S(x,t+u)\to0$ for every fixed $u$. One direction is dominated convergence. For the other, $|\partial_t S|$ is uniformly bounded since $\|\partial_t W(t)\|=\|[H,W]\|\le 2J|\mathrm{supp}(W)|$ and the split norm is at most operator norm. A subsequence with $S\ge\epsilon$ at one fixed offset would give an interval of fixed positive length and strictly positive kernel mass, a contradiction. Thus stable vanishing beyond a cone transfers to $\mathcal H$ as well. The [ray calculation and examples](front.md) show why the three notions of front must be distinguished.
