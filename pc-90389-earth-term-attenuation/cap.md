# A localized obstruction for every array

Use the conventions and hypotheses of [the theorem](proof.md). Set $H=L^2/N$, $\ell=L/N$. Thus $H\to\infty$, $\ell\to0$ and $\log L=o(H)$. The cap and concentration framework comes from Zhang and Cui, Sections 3–5 of the [proposal note](https://github.com/DelicateNorman/pulsar-sky-resolution/blob/b896d2f40fc52c9ab23a1d42e47820fc35c2bd0b/proof.md). Here we count separated complex poles, truncate two exterior poles by **total** order and balance the two errors at every radius.

## Local rank

Fix
$$
 A=.64,\quad b=.516,\quad a=.41,\quad t=.878,\quad d=.0878.
$$
By averaging over centers, there is a cap of radius $A\ell$ containing $k\le k_0 H$ pulsars, $k_0=A^2/4$. Call those pulsars interior. Work on the smaller cap $D$ of radius $b\ell$. Rotate its center to the north pole. Use stereographic coordinates
$$
 n=\frac{(2\Re z,2\Im z,1-|z|^2)}{1+|z|^2},
 \qquad m=\frac{(1-z^2,i(1+z^2),-2z)}{1+|z|^2}.
$$
The real and imaginary parts of $m$ are orthonormal tangents. For the pulsar with coordinate $c$ we get, by the tangent projection and direct factorization,
$$
 F_c=\frac{(p\cdot m)^2}{2(1-p\cdot n)}
 =\frac{(c-z)(1+\bar c z)^2}{(1+|z|^2)(1+|c|^2)(\bar c-\bar z)},
 \qquad K_{pq}=\Re(F_c\overline{F_{c'}}).
$$
In particular $|F_c|=(1+p\cdot n)/2\le1$ almost everywhere. The coordinate at infinity gives $z^2/(1+|z|^2)$. Null sets play no role.

At angular radius $s\ell$, $0\le s\le b$, an exterior factor has a geometric series in $\bar z/\bar c$ of ratio at most $s/A$ in modulus by monotonicity of $\tan u/u$. Its prefactor, obtained by multiplying $F_c$ by $1-\bar z/\bar c$, is bounded by two, uniformly even when $c$ approaches the cap. Treat infinity as ratio zero. Let $m_0=\lceil dH\rceil$. Keep interior factors exact. For one exterior factor truncate before $m_0$. For two exterior factors retain the terms with sum of indices below $m_0$. The error in each pair is bounded by
$$
 C(m_0+1)(s/A)^{m_0}
$$
because there are $j+1$ terms at total order $j$ and $b/A<1$.

After removing the common $(1+|z|^2)^{-2}$ the following complex dimension bounds hold.

* Two interior factors have common denominator $\prod_{c\ {\rm interior}}(\bar c-\bar z)(c-z)$. Numerators have separate degrees at most $k+2$, hence at most $(k+3)^2$ dimensions.
* For one interior $F_c$ and one conjugate exterior factor clear only $\prod_{c\ {\rm interior}}(\bar c-\bar z)$. Degrees in $\bar z,z$ are at most $k+2,m_0+2$, respectively. Include the other orientation as well.
* With two exterior factors the numerator has total degree at most $m_0+5$, hence at most $(m_0+6)(m_0+7)/2$ dimensions.

The summed space is conjugation invariant, so its real-valued part has real dimension at most this sum. Equivalently, real-valued independent kernels over the reals remain independent over the complex numbers. Count only the span of the bounded approximants. We do not integrate arbitrary common-denominator basis elements. The rank on $D$ is at most
$$
 (k_0^2+2k_0d+d^2/2+o(1))H^2. \tag{C1}
$$

## Concentration and cancellation

On the space of degree at most $m_1=\lfloor tL\rfloor$ compress multiplication by the indicator of the concentric cap of radius $a\ell$ and probability area $\rho$. The eigenvalues belong to $[0,1]$ and sum to $\rho(m_1+1)^2$ by the constant diagonal of the spherical projection. At least $(1-1/L)\rho(m_1+1)^2$ eigenvalues are at least $\rho/L$, since all those below can contribute at most $\rho(m_1+1)^2/L$. Thus the associated subspace has dimension at least
$$
 ((ta/2)^2+o(1))H^2,
$$
strictly exceeding (C1) by a leading coefficient margin greater than $0.000074$. A unit vector $g$ in that subspace has norm at least $\sqrt{\rho/L}$ on the inner cap.

Form the real polynomial multiplier
$$
 V(n)=T_{L-m_1}\left(\frac{2 n\cdot e+1-\cos(b\ell)}{1+\cos(b\ell)}\right)
$$
where $e$ is the cap center and $T$ denotes Chebyshev polynomials of the first kind. Choose a unit $g$ in that subspace so that $Vg$ annihilates **on $D$** all approximants. This is possible by real dimension. The normalized $f=Vg/\|Vg\|_2$ belongs to $\mathcal H_L$ since polynomial degrees add on the sphere.

Outside $D$, $|V|\le1$. At radius $s\ell$ inside it,
$$
 \log V(n)=(1-t)\sqrt{b^2-s^2}\,H+o(H)
$$
uniformly. Indeed the argument is $1+(b^2-s^2)\ell^2(1+O(\ell^2))/2$ by the sine product for the cosine difference. Apply the inverse hyperbolic cosine and then the Chebyshev formula. Consequently
$$
 \log\|Vg\|_2\ge E H+o(H),\qquad E=(1-t)\sqrt{b^2-a^2}>.0382 .
$$
Here $\rho/L$ costs only a polynomial factor. For $0<s\le b$,
$$
 d\log(A/s)-(1-t)\sqrt{b^2-s^2}>0. \tag{C2}
$$
In fact after putting $y=\sqrt{1-s^2/b^2}$ the expression becomes $d\log(A/b)-(d/2)\log(1-y^2)-(1-t)by$. Its minimum occurs at $y=2(1-t)b/(\sqrt{d^2+4(1-t)^2b^2}+d)$, between $.5217849$ and $.5217850$. The value exceeds $.000012$ by substitution. See [the rational checks](check.py).

It follows from (C2) that on $D$ the product of $V$ with the pointwise approximation error costs at most $\exp(o(H))$. At $s=0$ the error vanishes almost everywhere in the sense needed for integration. Outside $D$ use $|K|\le1$. Since $\|g\|_1\le1$, every off-diagonal response of $f$ is bounded by $\exp(-EH+o(H))$ uniformly in the array. This proves the claimed lower bound on the attenuation exponent.
