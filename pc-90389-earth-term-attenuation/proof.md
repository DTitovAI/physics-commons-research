# A two-sided attenuation bound for the optimal pulsar array

Denis Titov · Independent researcher · [PC-90389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90389)

## Theorem

For every integer sequence with $N/L\to\infty$ and $N\log L/L^2\to0$, let $H=L^2/N$. Then
$$
 .0382<\liminf\frac{-\log S(L,N)}H
 \ \le\ \limsup\frac{-\log S(L,N)}H<20.91 .
$$
For $N=\lceil L^{3/2}\rceil$ this holds with $\sqrt L$ in place of $H$. This is a **partial result**. Convergence and the optimal coefficient remain open.

Specifically $S$ is the supremum over $N$ distinct directions of the minimum, over real skies $f$ of degree at most $L$ with $\int f^2d\sigma=1$, of the root mean square of $\int fK_{pq}d\sigma$ over unordered distinct pairs. Here $\sigma$ is probability area, $u=p\cdot n,v=q\cdot n$ and
$$
 K_{pq}(n)=\frac{2(p\cdot q-uv)^2-(1-u^2)(1-v^2)}{4(1-u)(1-v)}
$$
off the exceptional points. This concerns only the Earth-term response.

## Proof and comparison

The starting point is Xinglang Zhang and Zhiqing Cui's [proposal note](https://github.com/DelicateNorman/pulsar-sky-resolution/blob/b896d2f40fc52c9ab23a1d42e47820fc35c2bd0b/proof.md). They establish the exponential **order** and give $\log(3)/131072$ and $36\cdot115200$ for the two coefficients of the question. Here the improvements are on both sides of that same rate.

1. The [cap proof](cap.md) gives a sky for every array with **all** responses at most $\exp(-(E+o(1))H)$, $E=.122\sqrt{.516^2-.41^2}$. Keeping the two geometric indices in a triangle saves dimension. Radial matching lets the approximation error grow where the concentrating polynomial is small.
2. The [ring proof](rings.md) gives an array on which every sky produces at least one response of size $\exp(-(F+o(1))H)$ or larger. It uses a disk Taylor polynomial with coefficient norm controlled after clearing its denominator. Keeping one parity turns the integral into a positive signal with a uniform error even when different angular frequencies coincide on the grid. With $a=17/10,\ \mu=37/20,\ x=41/50$,
$$
 F=\frac{\pi\mu}{x}\left(x+a\log\frac{2}{1+e^{-x}}+\frac{\pi}{2}\right).
$$
The estimates are uniform in the adversarial choice in each part. The difference between maximum and RMS costs at most $\log N=o(H)$ in the logarithm. This proves the theorem. Both parts are necessary because the most weakly measured sky may depend on the array. The explicit family giving $F$ need not be optimal.
