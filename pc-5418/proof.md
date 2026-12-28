# Double sphere zeros in every dimension at least eight

Denis Titov · Independent researcher · DTitovAI · solver

Partial result for [Physics Commons PC-5418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5418). The source question is [Cohn, Kumar, Miller, Radchenko and Viazovska, Open Problem 7.1](https://arxiv.org/pdf/1902.05438#page=93). Their interpolation theorem covers double nodes in dimensions 8 and 24, with fewer nodes needed in dimension 24. [Stoller, Theorem 1 and Corollary 1.1](https://arxiv.org/pdf/2002.11627#page=2) concern the simple-node setting. The argument below proves uniqueness. It gives no interpolation basis.

## 1. Result

Use $\widehat f(y)=\int f(x)e^{-2\pi i x\cdot y}\,dx$.

**Theorem.** Let $d\ge8$. Let $0=a_0<a_1<\cdots$ and $0=b_0<b_1<\cdots$ be unbounded sequences. For some $c>0$ assume
$$
 a_{n+1}-a_n\le2c,\qquad b_{n+1}-b_n\le2/c .
$$
If a radial Schwartz function $f$ and its radial derivative vanish at every $\sqrt{a_n}$ for $n\ge1$, and $\widehat f$ and its radial derivative vanish at every $\sqrt{b_n}$ for $n\ge1$, then $f=0$. No condition at the origin is needed.

Taking $c=1$ and $a_n=b_n=2n$ answers the $k=2$ question affirmatively for all $d\ge8$, including the odd dimensions in that range. The proof in §§2–3 is independent of any computer checks. Section 4 removes radiality for sphere data. Section 5 gives a quantitative estimate for regular nodes in dimensions above eight. Section 6 explains the limitation for higher orders.

## 2. A cell inequality

Scaling $f(x)$ to $f(\sqrt c\,x)$ divides the squared physical radii by $c$ and multiplies the squared Fourier radii by $c$. Assume henceforth $c=1$. Write $p=d/2$ and for either $g=f$ or $g=\widehat f$ put
$$
 h_g(s)=s^{p-1}g(\sqrt{s})\quad(s>0),\qquad h_g(s)=0\quad(s\le0).
$$
Smooth radial functions have smooth profiles in the squared radius up to the origin, by even Taylor expansion with differentiated remainders. Since $p\ge4$, $h_g$ is $C^2$ across zero and belongs to $H^2(\mathbb R)$. At every node in its corresponding squared-radius sequence both $h_g$ and $h'_g$ vanish. This includes the leftmost node zero by the weight alone.

On a cell $[a,a+L]$ between successive nodes, $h'_g$ is periodic in the trace sense with mean zero. By the Fourier series on that cell,
$$
 \int_a^{a+L}|h''_g|^2\ge (2\pi/L)^2\int_a^{a+L}|h'_g|^2
 \ge \pi^2\int_a^{a+L}|h'_g|^2.
 \tag{1}
$$
Equality between the two ends requires $h'_g=0$ on a shorter cell. On a length-two cell only the first harmonics are possible and their value at the endpoint must be zero. Thus $h'_g=A\sin(\pi(s-a))$ there, also for complex data.

Set $\sigma_d=|S^{d-1}|$ and
$$
 G_g(t)=\int_{\mathbb R^d}g(x)e^{\pi i t |x|^2}\,dx
       =\frac{\sigma_d}{2}\int_{\mathbb R} h_g(s)e^{\pi i t s}\,ds .
$$
Plancherel gives $\int t^{2j}|G_g|^2=\sigma_d^2\|h_g^{(j)}\|_2^2/(2\pi^{2j})$ for $j=0,1,2$. Summing (1) yields
$$
 I_g=\int_{\mathbb R} (t^4-t^2)|G_g(t)|^2\,dt\ge0 .
 \tag{2}
$$

## 3. Inversion and the boundary dimension

For real $t\ne0$,
$$
 |G_g(t)|=|t|^{-p}|G_{\widehat g}(-1/t)|.
 \tag{3}
$$
Indeed pair $g$ with $\exp(-\pi(\epsilon-it)|x|^2)$ for $\epsilon>0$. Fourier transformation of the even Gaussian replaces it by $(\epsilon-it)^{-p}\exp(-\pi |y|^2/(\epsilon-it))$ against $\widehat g$. Both limits follow by dominated convergence for fixed $t\ne0$.

Let $U=|G_f|^2+|G_{\widehat f}|^2$. As the second Fourier transform is reflection, the change of variables $t=-1/x$ in the exterior integral gives
$$
 \begin{aligned}
 I_f+I_{\widehat f}
 &=\int_{-1}^1\big[(x^4-x^2)+(x^{-4}-x^{-2})|x|^{2p-2}\big]U(x)\,dx\\
 &=\int_{-1}^1 x^2(1-x^2)(|x|^{d-8}-1)U(x)\,dx\le0 .
 \end{aligned}
$$
The last inequality holds at $d=8$ as an identity. Each integral in (2) is nonnegative. Thus both are zero and **each cell** attains equality in (1).

On every cell $h''_f$ has the same value at the two endpoints, by the equality cases above. Continuity across the nodes propagates one common value along the whole half-line. It is zero since $h''_f(0)=0$. All sine amplitudes vanish, so $h_f=0$ and $f=0$. This argument handles the critical dimension without assuming strict negativity in the transformed integral.

## 4. Angular components

For general Schwartz data on $\mathbb R^d$, $d\ge2$, assume the same value and normal derivative conditions everywhere on the respective spheres. Then every spherical harmonic component of degree $\ell$ with $d+2\ell\ge8$ vanishes. In particular there is no radiality restriction when $d\ge8$.

Here are details of the dimension shift. Take a real harmonic homogeneous polynomial $P$ of degree $\ell$, and write
$$
 u(r)=r^{-\ell}\int_{S^{d-1}}f(r\omega)P(\omega)\,d\omega
$$
and $v$ likewise for $\widehat f$, using surface measure. Taylor expansion at zero and orthogonality of $P$ to degrees below $\ell$ and to opposite parity show that $u,v$ extend as even smooth profiles, with rapid decay of all derivatives at infinity. Use them as radial functions in $m=d+2\ell$ variables. They satisfy $v=(-i)^\ell\widehat u_m$, where the transform is in dimension $m$.

Indeed the Fourier transform of $P(y)e^{-\pi b|y|^2}$ for $b>0$ is $(-i)^\ell b^{-m/2}P(x)e^{-\pi|x|^2/b}$, by differentiating the Gaussian (all trace contractions vanish by harmonicity). Pairing with $f$ gives
$$
 \int_0^\infty v(r)e^{-\pi b r^2}r^{m-1}\,dr
 =(-i)^\ell b^{-m/2}\int_0^\infty u(r)e^{-\pi r^2/b}r^{m-1}\,dr.
$$
The right side is the Gaussian pairing of $(-i)^\ell\widehat u_m$ with the common sphere area divided out. Uniqueness of the Laplace transform in $r^2$ proves the assertion. The positive-radius double zeros pass to $u,v$ by differentiation. Apply the theorem degree by degree and use completeness of spherical harmonics.

## 5. A sample defect bound for $d>8$

For a radial Schwartz function without vanishing assumptions, take regular squared radii $2n$. The following weighted bound measures the interior Gaussian transform via the samples:
$$
 \int_{-1}^1 |t|(1-|t|^{p-4})(|G_f(t)|+|G_{\widehat f}(t)|)\,dt
 \le \sigma_d\sum_{g=f,\widehat f}\sum_{n\ge1}
 \left(\frac{|h_g(2n)|}{3}+\frac{|h'_g(2n)|}{\pi}\right).
 \tag{4}
$$
The sum over $g$ counts the two inputs with multiplicity. To see this, periodize $G=G_g$ and $tG$ with period one, writing their sums as $A(t),D(t)$. The sums converge absolutely and uniformly on $[0,1]$ by (3) and boundedness at zero. Their Fourier coefficients at $n$ are $\sigma_d h_g(2n)$ and $i\sigma_d h'_g(2n)/\pi$, respectively, by inversion. They vanish at nonpositive indices and decay rapidly at positive indices.

For $0<t<1$, $D+(1-t)A$ and $tA-D$ isolate $G(t)$ and $G(t-1)$ respectively, plus outside translates. For every outside integer $j\notin\{-1,0\}$ the combined coefficient in the weighted triangle inequality is
$$
 t|j+1|+(1-t)|j|=|t+j|.
$$
It follows that the integral of $|tG|$ inside $(-1,1)$ is bounded by that outside plus the integral over $(0,1)$ of $2t(1-t)|A|+|D|$. Use the Fourier coefficients for the latter. The exterior integral becomes $\int_{-1}^1|x|^{p-3}|G_{\widehat g}(x)|\,dx$ by (3). Adding both inequalities gives (4).

## 6. Boundary of this method

Below dimension eight the sign comparison in §3 reverses, even where the same Sobolev argument is legitimate. For the next order one might try the length-three cell multiplier
$$
 M(t)=(t^2-1)(t^2-1/9)^2.
$$
It has the two interior first-harmonic zeros of the antiperiodic expansion. But the paired symbol $M(x)+|x|^{d-2}M(-1/x)$ is strictly positive at $x=1/3$ and hence on a neighborhood for every fixed dimension. This rules out that pointwise sign proof. It says nothing against uniqueness itself. The radial cases $k=2,\ 1\le d\le7$ and the general $k\ge3$ question are left unresolved by this work.
