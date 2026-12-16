# A sharp scale for rare holes under a finite stealth tolerance

## 1. Periodic upper bound

Use angular wave vectors $k\in(2\pi/L)\mathbb Z^3$, vertex density $\rho=N/L^3$ fixed, and
$$
 S(k)=\frac1N\left|\sum_{a=1}^N e^{-ik\cdot x_a}\right|^2.
$$
Assume $S(k)\le\tau$ for **all** $0<|k|<K$, with $K>0$ fixed as $L$ grows. This is a condition on the vertices. The following estimate controls a particular mechanism for spectral closure. A vertex-free ball of radius $R\le L$ in the periodic extension satisfies
$$
 R\le 4\pi/K\quad\text{or}\quad
 R^3\le \frac{625}{3\rho}\sqrt{N\tau}.                         \tag{1}
$$
For $\tau=0$ one has $R\le 2\pi/K$. Bounded holes for exact stealth are known, see e.g. [Ghosh and Lebowitz, Theorems 1.1–1.2](https://arxiv.org/abs/1707.04328) and the numerical study of [Zhang, Stillinger and Torquato](https://arxiv.org/abs/1705.04415). Our focus is the finite tolerance and the matching graph construction below. Constants in (1) are not optimized.

Take an $L^2$-normalized $g$ with smooth Fourier transform compactly supported in the ball of radius $\lambda/2$ and form the Schwartz function
$$
 f(x)=(1-|x|^2/R^2)|g(x)|^2 .
$$
Its Fourier support lies inside $|k|<\lambda$. Write $u=\int |x|^2 |g(x)|^2\,dx/R^2$. Then $\widehat f(0)=1-u$ and $|\widehat f(k)|\le 1+u$ in the convention $\widehat f(k)=\int e^{-ik\cdot x} f(x)\,dx$. By Plancherel and approximation in $H^1_0$ of the first Dirichlet eigenfunction in the Fourier ball, $u$ can be taken arbitrarily close to $(2\pi/(\lambda R))^2$. Indeed the radial ground state of a three-ball of radius $a$ is proportional to $\sin(\pi r/a)/r$.

Center the function on the hole and sum over all periodically repeated vertices. The sum is nonpositive by its sign outside the ball. Its constant Fourier contribution is $\rho(1-u)$ and, for $\lambda\le K$, every nonzero term has modulus at most $(1+u)\sqrt{N\tau}/L^3$. Setting $\lambda=K$ proves the exact-stealth statement when $\tau=0$. For $R>4\pi/K$ choose $\lambda=4\pi/R$. There are at most $(1+4L/R)^3\le125 L^3/R^3$ terms. Letting $u\to1/4$ gives (1). An air ball in a network that includes its rod endpoints is necessarily vertex-free.

For exact stealth, local vertex counts are also uniformly bounded. Use a fixed nonnegative $|g|^2$, with Fourier support inside the cutoff and positive on a neighborhood of zero, obtained using the same smaller Fourier ball. Its sum over repeated vertices at every translation is exactly $\rho\|g\|_2^2$. This bounds counts in sufficiently small balls. The same gives a uniform bound if $N\tau$ is bounded, by the triangle inequality for the nonconstant terms. Combined with bounded bond lengths and degree this supplies the local compactness in [maxwell.md](maxwell.md).

## 2. Matching exponent with bounded rods

Suppose a starting sequence of connected simple four-regular networks is exactly stealthy for a fixed cutoff as above, has bounded edge lengths and has a limiting filling fraction when drawn with a fixed tube radius. The result is conditional on such starting networks. It applies equally to fixed density examples such as periodically repeated diamond networks with cutoff below their first nonzero Bragg vector. For prescribed tolerances $\tau_N$ with $N\tau_N\to\infty$ and $\tau_N=o(N)$ we can change a vanishing fraction of the network and obtain

* the same count, graph connectivity, degree four, a uniform maximum edge length and uniform local vertex-count bounds,
* the same limiting filling fraction, contrast, weak empirical local geometry and mean of bounded finite-range observables, including bounded-range bond and angle energies,
* $S(k)\le\tau_N$ on the whole prescribed low-frequency band, and
* an air ball of radius at least $c(N\tau_N)^{1/6}$.

Here connectivity means the network remains connected, without requiring identical adjacencies. Separation can also be kept uniformly positive if present initially, with a possibly smaller bound. The construction permits atypical local angles and lengths. It does not assert a realization by a particular optimization algorithm or a prescribed hard pointwise bound on tetrahedral angles.

**Geometry.** Choose a large fixed mesh size $s$, then $R=ms$ with integer $m\to\infty$ and $R=o(L)$. In one translated cube $[-2R,2R]^3$ remove all $M$ vertices and all incident bonds. Avoid boundary ties by translation. There are constants $c_1,c_2>0$ independent of $s,R,L$ such that $c_1 R^3\le M\le c_2R^3$ for large $R$. The upper bound uses the uniform local count and the lower one follows by packing disjoint balls of radius greater than $2\pi/K$ in the cube. Keep the exterior and the exterior ends of cut bonds. If the original maximum bond length is $B$, take $s>2B$. Every cut end has a removed neighbor in the outermost layer of mesh cells. Assign that end to the cell of its removed neighbor. Each outer cell gets at most $C(s+1)^2$ ends since only a layer of thickness $B$ contributes, the local count is bounded and the degree is four.

Use the shell of $56m^3$ mesh cubes left after removing the inner cube $[-R,R]^3$. Redistribute all $M$ vertices as evenly as possible over the shell cells. The resulting cell populations lie between $c_3s^3$ and $c_4s^3$ for fixed positive constants once $s$ is large. They can be placed with a fixed positive minimum separation from each other and cell walls by using a sufficiently fine grid and small generic perturbations.

**Edges.** The face adjacency graph of the shell is connected. Put two links on each edge of a spanning tree. Add a third link to its parent for each nonroot cell whose subtree has an odd total number of exterior ends. Thus the number $p$ of required endpoints per cell, counting its exterior ends and incident tree links, is even. At the root this follows because the total number of cut bonds is even by degree four. We have $p\le C(s+1)^2+18$, so we may fix $s$ so large that every cell population $k$ is at least $2p+5$.

On $k$ vertices in cyclic order use all edges of offsets one and two. Delete a matching of $p/2$ offset-two edges. Such a matching exists since the offset-two graph is a union of cycles of length at least three and a matching of size at least $k/3$ exists in it. The cycle of offset one is intact. The $p$ freed endpoints are distinct. Attach one per prescribed link end or exterior end. This gives a simple connected four-regular graph. Each component of the exterior has an exterior end by original connectivity. The same argument works in the periodic extension if the original lift was connected, since replacing all removed vertices in each copy of the cube by a connected subgraph preserves paths. All new edges have length bounded by $B+2\sqrt3 s$. Generic positions avoid accidental intersections of center lines. Tubes may overlap as usual.

No retained exterior bond can reach the central region since its length is at most $B$. The new bonds have endpoints in the shell or exterior and bounded length. After thickening by a fixed radius, $B(0,R/2)$ is air for large $m$. Only a region of volume $O(R^3)$ and order $R^3$ vertices or bonds have changed. This proves the filling and empirical assertions, since for any fixed observation radius the enlarged region is still negligible. It also preserves a limiting mean Keating energy when the reference lengths and elastic coefficients are fixed, by bounded lengths and degrees.

**Fourier cost.** For each constrained wave vector the old sum was zero and the new sum has magnitude at most $2M$. Thus $S(k)\le4c_2^2 R^6/N$ simultaneously. Set $m=\lfloor c(N\tau_N)^{1/6}/s\rfloor$ for a sufficiently small fixed $c>0$. This proves all the claims. The exponent in (1) is therefore sharp up to constants in this relaxed class, even if $\tau_N\downarrow0$ slowly enough that $N\tau_N\to\infty$. By (2) of [maxwell.md](maxwell.md) the modified cells have transverse spectral distance $O((N\tau_N)^{-1/6})$ on every compact positive frequency interval for every Bloch phase. The first finite sample can be kept unchanged.

## 3. Interpretation

The fixed-cutoff exact constraints prevent diverging air balls, as do per-mode tolerances of order $1/N$. This rules out **one mechanism** for closing the gap. Resonant dielectric defects without such balls remain possible. The construction for larger tolerances proves what uniform Fourier errors and bulk statistics alone allow. There is no claim that such modified cells are WWW or Keating minima. Deciding the optimized family would require control of the actual limiting coefficient patches, or a different spectral argument.
