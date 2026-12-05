# Which spectra maximize and minimize magnetic reheating at a fixed integral scale?

In the fast-magnetosonic prescription of Saga, Tashiro and Yokoyama, let $\nu$ be the normalized initial magnetic *energy* measure on $k\in[10^4,10^8]\ \mathrm{Mpc}^{-1}$. Set $k_0=10^4\ \mathrm{Mpc}^{-1}$, $x=k_0/k$, $l=10^{-4}$, $u=1$. We prescribe the energy-weighted inverse wavenumber $\ell=\int k^{-1}\,d\nu$ and write $m=k_0\ell=\int x\,d\nu$. With this convention $m=0.5$ means $\ell=50$ comoving pc. For a convention with an extra $2\pi$, multiply every quoted integral scale by $2\pi$. No coherence scale has been assumed measured here. Energy-weighted inverse wavenumbers are a customary measure of the field scale. [Kahniashvili et al.](https://arxiv.org/abs/1212.0596)

Let $d(z)=7.44\,10^{-6}(1+z)^{3/2}\,\mathrm{Mpc}^{-1}$, $A=2[k_0/d(10^9)]^2$, $D=2[k_0/d(2\,10^6)]^2$, and
$$f(x)=e^{-A/x^2}-e^{-D/x^2}.$$
The fractional heat input is $Q=(B/3.24\,\mu{\rm G})^2\int f\,d\nu$ and the stipulated historical bound is $Q<0.0771$. These are the published model and frozen normalization. [Saga, Tashiro and Yokoyama, Eqs. (2)–(11)](https://arxiv.org/abs/1708.08225)

**Theorem.** There is a unique contact point $v\in(0.42476976425330,0.42476976425331)$ solving
$$ (1-v)f'(v)=f(1)-f(v) $$
in the open interval $(l,1)$. For every specified $m\in[l,1]$ the complete interval of possible values of $\int f\,d\nu$ is $[L(m),H(m)]$, where
$$
L(m)=f(l)+(m-l)\frac{f(1)-f(l)}{1-l},\quad
H(m)=
\begin{cases}
f(m), & l\le m\le v,\\
f(v)+(m-v)f'(v), & v\le m\le1 .
\end{cases}
$$
The minimum uses just the two band endpoints. The maximum uses the single line $x=m$ up to $v$ and the two lines $v,1$ above it. In either two-line case, with support points $r<t$, the weights are $(t-m)/(t-r)$ and $(m-r)/(t-r)$.

**Derivation.** Apart from the positive factor $2/x^6$, the curvature is
$$ A(2A-3x^2)e^{-A/x^2}-D(2D-3x^2)e^{-D/x^2}. $$
Throughout the band $x^2>2A/3$. Up to $x^2=2D/3$, curvature is negative. Above it, the curvature is positive exactly when
$$ \frac{D}{A}\frac{3x^2-2D}{3x^2-2A}\exp[-(D-A)/x^2]>1 . $$
Both variable factors increase strictly there, the product starts at zero and exceeds 1 at the right endpoint. Thus $f$ changes once from concave to convex; the inflection is in $(0.54872041881237,0.54872041881238)$.

For the upper envelope, $g(x)=(1-x)f'(x)+f(x)-f(1)$ has derivative $(1-x)f''(x)$. It decreases to a negative minimum and then increases to $g(1)=0$. Since $g(l)>0$ there is exactly one interior zero $v$. Between $v$ and 1 the tangent chord lies above the graph: the derivative of graph minus chord is first negative and can change to positive at most once, with zero difference at both endpoints. Combining the tangent chord with the initial concave segment gives a concave majorant. Its expectation is bounded above by its value at $m$ by Jensen, and the listed one- or two-line spectra attain it.

For the lower envelope put $s=[f(1)-f(l)]/(1-l)$. The endpoint derivatives obey $f'(l)>s$ and $f'(1)<s$. By the single change of curvature, $f'-s$ crosses zero exactly once in the band interior. Hence the entire graph lies above the endpoint chord. The endpoint mixture attains the lower bound. Convex mixtures of any two probability measures with the prescribed mean keep that mean, so all intermediate heating values are attained as well. All signs and numerical enclosures stated here are checked by outward-rounded ball arithmetic. [Independent certificate](certify.py)

It follows that the supremum of amplitudes satisfying the strict heat constraint for **every** spectrum at the given $\ell$ is $3.24\sqrt{0.0771/H(m)}\,\mu{\rm G}$. For **at least one** spectrum it is $3.24\sqrt{0.0771/L(m)}\,\mu{\rm G}$. Neither upper endpoint is included under the corresponding strict constraint. If the integral scale is unknown, maximize $f$ at $x_*=\sqrt{(D-A)/\log(D/A)}$. The uniform field endpoint then lies between 0.89964720151422 and 0.89964720151423 microgauss. This comparison uses the fixed thermalization model and historical heating limit; the extra decimal places quantify the model calculation. They are not observational precision. [Fixed task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-138) · [All enclosures](verification.json)
