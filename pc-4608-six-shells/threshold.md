# A scale-free test from six low shells for the fixed SQG problem

Denis Titov (DTitovAI) · PC‑4608 · 12 December 2026 · Developed with OpenAI Codex

## The observable and its threshold

Use the torus, viscosity $\nu>0$, damping $\alpha=0.1$, Fourier convention and normalised input of [the companion note](proof.md). Assume the two ordinary stationary Itô identities for half the variance and half the squared $\dot H^{-1/2}$ norm. The scalar is real with zero mean. With $n=|k|^2$, $a_n=1/\sqrt n$, write
$$
 V_k=\mathbb E|\theta_k|^2,\qquad S=\{k:0<|k|\le3\},\qquad
 D_k=(\nu n+\alpha{\bf1}_S)V_k,\qquad
 \epsilon=\nu\sum_{k\ne0} n V_k .
$$
In this note $\epsilon$ denotes $\epsilon_\nu$ in the question. Put
$$
 r=\frac{\sum_{k\ne0} a_n e^{-n/9}}{\sum_{k\ne0} e^{-n/9}}
   =0.47041769451855\ldots,\qquad q=1/\sqrt{10}.
$$
These are the exact lattice sums for the specified law. The stationary balances are
$$
 \sum D_k=1,\qquad \sum a_n D_k=r.                           \tag{1}
$$
For the first, advection preserves the squared norm. For the second, multiply by $\Lambda^{-1}\theta$ and integrate by parts. The velocity is perpendicular to its stream-function gradient. The respective Itô inputs are $1$ and $r$. These two balances and the use of spectral centroids are established background, see [Valade, Bec and Thalabard, equations (7)–(10)](https://arxiv.org/html/2503.16294v1). We take the lattice value for the card directly, without substituting a continuum or rounded injection scale.

Our first test uses only the following ratio of the six low shell powers:
$$
 a=\frac{\sum_{S}a_n V_k}{\sum_S V_k} .
$$
It does not require their overall normalization, the high-frequency spectrum, a scale-separation hypothesis or the magnitude of a dissipation scale. Write $p=1/2-r>0$, $d=r-1/\sqrt5>0$ and
$$
 \tau=\frac{p+d}{p/4+d/5}=4.38556555\ldots,\qquad
 \beta=(\tau/4-1)p=(1-\tau/5)d=0.00285147952\ldots .
$$

**Theorem 1.** For every viscosity,
$$
 \boxed{\quad a>r,\qquad
 \frac{a-r}{r}\ \le\ \frac{\epsilon}{1-\epsilon}\
       \le\ \frac{(1+10\nu\tau)(a-r)}{\beta}.\quad}             \tag{2}
$$
Both constants are sharp as uniform multipliers at small viscosity for the relaxation to (1). In particular $\epsilon\to0$ **if and only if** $a\to r$. A positive lower limit is equivalent to $\liminf a>r$. For bounded viscosities $\epsilon$ and $a-r$ are comparable, including for arbitrarily slow decay. This is a classification test. It does not imply convergence to a particular nonzero value from separation alone.

**Proof.** Let $s=\sum_{k\notin S,k\ne0}D_k$. Then $r\le1-s+qs$, so $s\le(1-r)/(1-q)<0.774502$. Consequently $1-\epsilon=\alpha\sum_S V_k\ge(1-s)/(1+90\nu)>0$. The second balance reads $r=(1-\epsilon)a+\sum a_n\nu n V_k$. Dropping its final term proves the lower multiplier. The key for the upper one is the following shift of the two balances:
$$
 (1+10\nu\tau)(1-\epsilon)(a-r)
  =\sum_{S}(1-\tau/n)(r-a_n)\nu n V_k
   +\sum_{k\notin S,k\ne0}(r-a_n)\nu n V_k.                  \tag{3}
$$
Indeed $(1-\epsilon)(a-r)=\sum(r-a_n)\nu n V_k$ by (1). The added term on the left uses $(1-\epsilon)=\alpha\sum_S V_k$. The low squared lengths are precisely $1,2,4,5,8,9$. For $n\le4$ both positive factors $(\tau/n-1)$ and $(a_n-r)$ decrease towards $4$. For $5\le n\le9$ both $(1-\tau/n)$ and $(r-a_n)$ increase from $5$. The chosen shift equalizes the two minima. Above the cutoff the factor is at least $r-q>\beta$. Hence the right side is at least $\beta\epsilon>0$, proving (2). The gap between **discrete** shells straddling the injection centroid makes the positive lower coefficient possible.

On the relaxation take $D$ supported on squared lengths $4,5$ with masses $d/(p+d),p/(p+d)$ respectively. All coefficients in (3) on this support are $\beta$. The upper multiplier is attained for each $\nu$. For sharpness of the lower multiplier as $\nu\to0$, support $D$ on $1,N^2$ with masses making the inverse-radius mean $r$. Sending $N\to\infty$ and $\nu\to0$ gives $a=1$ and $\epsilon\to1-r$. Here and below these examples refer to spectra satisfying two totals. They need not be stationary solutions with this noise.

## What vanishing dissipation would require

For a direct comparison define normalised weighted **per-mode** averages
$$
 A=\sum_{n\le4}(a_n-r),\quad B=\sum_{5\le n\le9}(r-a_n),\quad
 X=\frac{\sum_{n\le4}(a_n-r)V_k}{A},\quad
 Y=\frac{\sum_{5\le n\le9}(r-a_n)V_k}{B}.
$$
Here every sum is over nonzero lattice vectors including both signs. The shell multiplicities are $(4,4,4,8,4,4)$. Thus $A=3.18341479\ldots$, $B=1.20142745\ldots$. By (2), $X>0$ and
$$
 R=Y/X<R_*:=A/B=2.64969373195\ldots,\qquad
 a-r=\frac{BX}{\sum_S V_k}(R_*-R).
$$
The prefactor is bounded above by $B(1-r)/A$ and below by $B/[A(1/p+1/d)]$, since the two group powers are at most $AX/p$ and $BY/d$. So the deviation $R_*-R$ also tracks $\epsilon$ up to uniform factors as $\nu\downarrow0$. Vanishing dissipation requires this specific enhancement of the outer damped modes relative to the inner ones. Even knowing $R\le\rho<R_*$ for all small viscosities suffices for a strictly positive lower limit. These are ensemble powers. The assertion does not concern the average of ratios from individual snapshots.

For example, if the shell powers **divided by multiplicity** are nonincreasing with radius, the similarly ordered weighted-mean inequality gives $a\ge\sum_{S}a_n/28$. Then
$$
 \epsilon\ge1-r/a\ \ge\ 1-\frac{28r}{\sum_S a_n}
        =0.13079245264\ldots .                               \tag{4}
$$
There is no assumption here that the forced dynamics have this monotonicity. The numerical constants in this note are enclosed in [threshold.py](threshold.py), using an alternating Taylor enclosure of $\exp(-1/9)$, integer square roots, outward rounding and a geometric bound on both tails outside a lattice square.

## Two further low statistics determine the best possible balance interval

The factors in (2) can be far apart. With known viscosity use additionally the two normalized moments
$$
 m=\frac{\sum_S n V_k}{\sum_S V_k},\qquad
 b=\frac{\sum_S (1+10\nu n)a_n V_k}{\sum_S V_k},
 \qquad W=1+10\nu m .
$$
Write $\lambda=\sum_{k\notin S,k\ne0}a_nD_k/s$ for $s>0$, and zero otherwise. Then $0\le\lambda\le q$, $s=1-(1-\epsilon)W$ and $r=(1-\epsilon)b+\lambda s$. In particular $b/W\ge r$, and
$$
 \epsilon=1-\frac{r-\lambda}{b-W\lambda},\qquad
 \boxed{\quad 1-\frac r b\le\epsilon\le 1-\frac{r-q}{b-Wq} .\quad} \tag{5}
$$
The fraction for $\epsilon$ is nondecreasing as a function of $\lambda$ since $b-Wr\ge0$. For fixed low shape every choice $0<\lambda\le q$ is obtained in (1) by distributing the missing high mass between two suitable high shells and scaling the low shape to match. In detail set $1-\epsilon=(r-\lambda)/(b-W\lambda)$ and $s=(b-Wr)/(b-W\lambda)$. The zero endpoint is a limit if $s>0$. Thus (5) gives the smallest closed interval from the full relative low spectrum and (1) alone. The two ends coincide if $s=0$.

One number $b$ already gives $ (b-r)/b\le\epsilon\le(b-r)/(b-q)$, since $b-r=b\epsilon-\lambda s$ and $s\le\epsilon$. Their ratio is at most $r/(r-q)<3.051$. This is useful when the raw gap in (2) is small.

Finally the error of the lower endpoint in (5) is exactly $\lambda s/b$. If $E_H=\sum_{k\notin S,k\ne0} V_k$ is known or bounded, Cauchy–Schwarz gives $\lambda s\le\sqrt{\nu s E_H}$. For uniformly bounded variance the error tends to zero and is $o(\epsilon)$ whenever $\epsilon/\nu\to\infty$. In that case (5) gives the leading coefficient even for a logarithmic decay. The proof of (2) and (5) requires no variance bound uniform in viscosity.

The open step in [PC‑4608](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4608) is to control the limiting low-shell shape from the stochastic dynamics. Neither the finite-resolution value near $0.34$ nor the two balances decide it.
