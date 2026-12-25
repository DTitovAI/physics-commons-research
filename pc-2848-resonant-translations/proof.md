# Continuous integrals of the bilinear torus Hamiltonian

## Statement and context

For PC-2848 the answer is **yes**. Write $x,z\in\mathbb T^n$ (period $2\pi$), with conjugate momenta $p,q\in\mathbb R^n$ and
$$H=p\cdot q+\varepsilon V(x),\qquad \varepsilon\in\mathbb R\setminus\{0\}.$$
Let $V$ be real analytic and have a nonzero Fourier coefficient at every nonzero integer frequency. Every continuous first integral on the **whole phase space** is constant on each joint level of $(H,q)$. In particular this holds under the cyclic-angle invariance required by the problem. We will derive that invariance too. The proof works for $n\ge 2$, including the requested $n\ge 3$.

The source is [V. V. Kozlov, Russian Mathematical Surveys 80 (2025), 743–761](https://doi.org/10.4213/rm10261e), Hamiltonian (1.7), the analytic result in §5 and the question on continuous integrals in item 3° of the concluding discussion. We keep the perturbation parameter fixed. We compare graphs at different frequencies without assuming transitivity on a reduced energy surface at a fixed frequency.

## 1. Frequencies available near every resonance

Use Euclidean norms and put $\tau=n+1$. There is a constant $c_n>0$ such that in **every** ball $B(q_*,r)$ there is a frequency $q$ with
$$|m\cdot q|\ge c_n r |m|^{-\tau}\quad (0\ne m\in\mathbb Z^n). \tag{1}$$
Indeed the slab violating a single inequality occupies volume at most $C_n c_n r^n |m|^{-1-\tau}$ in that ball, by slicing perpendicular to $m$. The sum converges, so choose $c_n$ small enough. Call a frequency good if it satisfies (1) for some $r>0$. Such frequencies form a dense set.

## 2. Graphs of the conserved momentum

The equations are $\dot x=q$, $\dot z=p$, $\dot p=-\varepsilon\nabla V$, $\dot q=0$. Write $V=\sum v_m e^{im\cdot x}$. At a good $q$ put
$$A_q(x)=\sum_{m\ne0}\frac{m v_m}{m\cdot q}e^{im\cdot x},
\qquad B_q(x)=\sum_{m\ne0}\frac{m v_m}{i(m\cdot q)^2}e^{im\cdot x}.$$
These are real by conjugate symmetry. Exponential Fourier decay and (1) justify all differentiations. In particular
$$(q\cdot\nabla)A_q=\nabla V,\qquad q\cdot A_q=V-v_0,\qquad (q\cdot\nabla)B_q=A_q.$$
Consequently $P=p+\varepsilon A_q(x)$ is conserved and $Z=z+\varepsilon B_q(x)$ has velocity $P$. For fixed $q,P$ the graph is a torus parametrized by $(x,Z)$ and the velocity is $(q,P)$.

For a dense set of $P$ this velocity has no nonzero integer relation. A relation involving only $q$ is impossible, and each other relation excludes one affine hyperplane of $P$. The straight flow is dense in this case, since all nonconstant Fourier characters have zero time average and trigonometric polynomials approximate continuous functions uniformly. A continuous first integral $F$ is constant on the graph. By approximating $P$ this holds on **every** such graph at that good $q$. Hence for arbitrary $x,x',z,z',p$,
$$F(x,z,p,q)=F\big(x',z',p+\varepsilon[A_q(x)-A_q(x')],q\big). \tag{2}$$
Taking $x'=x$ and using density in $q$ already proves independence of $z$ on the full phase space. We suppress $z$ below.

## 3. A finite translation from a single resonance

Fix a primitive nonzero $k\in\mathbb Z^n$. First take $q_*\in k^\perp$ with precisely the integer relations $\mathbb Zk$. Such points are dense in the hyperplane since all further relations lie in countably many proper subspaces. For $r_j\downarrow0$ choose $q_j\in B(q_*,r_j)$ by (1) at that radius. Put
$$\delta_j=k\cdot q_j,\qquad h_j=\frac{t\delta_j}{|k|^2}k,\qquad t\in\mathbb R.$$
Then $0<|\delta_j|\le |k|r_j$ and $|h_j|\le |t|r_j$. Set
$$U_k(\theta)=\sum_{\ell\ne0} v_{\ell k}e^{i\ell\theta}.$$
The contribution of the multiples of $k$ to $A_{q_j}(x)-A_{q_j}(x+h_j)$ is exactly
$$k\frac{U_k(k\cdot x)-U_k(k\cdot x+t\delta_j)}{\delta_j}
\longrightarrow -t k U'_k(k\cdot x).$$
For every other nonzero $m$ the individual difference tends to zero since $m\cdot q_*\ne0$. Its norm is bounded by
$$\frac{|m||v_m||m\cdot h_j|}{|m\cdot q_j|}
\le c_n^{-1}|t|\,|m|^{\tau+2}|v_m|.$$
This majorant is summable independently of $j$. The full remainder tends to zero. This use of the radius in (1) avoids any Diophantine assumption on the limiting resonance.

In (2) take $x'=x+h_j$ and leave $p$ fixed. Both endpoints in the original coordinates have finite limits, even if their common $P$ becomes unbounded. Continuity gives
$$F(x,p,q_*)=F(x,p-\varepsilon t k U'_k(k\cdot x),q_*).$$
The real analytic function $U_k$ is nonconstant. Its derivative is nonzero on a dense set of angles. There the shift can be any multiple of $k$. Passing to the limit in this last invariance **with the shift fixed** gives it for every $x$. Finally approximate any point of $k^\perp$ by the simple resonances just considered. Thus
$$F(x,p,q)=F(x,p+a k,q)\qquad (k\cdot q=0,\ a\in\mathbb R). \tag{3}$$

## 4. All joint levels, including the singular ones

For rational nonzero $q$, the space $q^\perp$ is spanned by primitive integer vectors by rational elimination. Composing (3) gives invariance under every shift $v\perp q$. For real $q\ne0$, take nonzero rational $q_j\to q$ and use the shifts
$v_j=v-(v\cdot q_j)q_j/|q_j|^2\to v$. At $q=0$ the coordinate vectors in (3) give arbitrary shifts. Hence for every $q$ and fixed $x$ the value depends on $p$ only through $p\cdot q$.

At good $q$, equation (2) now compares any two points of equal energy. Indeed its target momentum has the required scalar product by $q\cdot A_q=V-v_0$. For a common nonzero $q$ and equal energies at $(x,p),(x',p')$, take good $q_j\to q$ and replace the second momentum by
$$p'_j=p'+\frac{(p-p')\cdot q_j+\varepsilon(V(x)-V(x'))}{|q_j|^2}q_j.$$
The energies match and $p'_j\to p'$. Pass to the limit. For $q=0$ equal energies mean $V(x)=V(x')$. By the shift invariance already proved we may use the **same** momentum at both points. Their energies then agree at every good $q_j\to0$, which finishes the proof even for disconnected level sets of $V$.

Only the nonconstancy of $U_k$ on each primitive line was needed in place of full Fourier support. The conclusion concerns continuous integrals defined globally. It makes no assertion that each individual flow on a joint level is dense, or that a factor through $(H,q)$ has any prescribed regularity.
