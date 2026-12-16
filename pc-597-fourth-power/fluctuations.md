# The electron fluctuation estimate

Continuation of [Sections 1–2](proof.md). This section proves (1) without a bound on the total number of particles.

## 3. A conditional estimate at one scale

Let $Q$ be a cube and $f$ real with support in $Q$, $|f|\le1$, and $\int_Q f=0$. Put $S=\sum_i f(x_i)$. For the moment condition on the set of labels in $Q$, the exterior coordinates, and all spins. Let $n$ be the number inside and let $u$ be the normalized modulus of the conditional wave function on $Q^n$. No symmetry is needed in this step. Write $P_i$ for averaging the $i$-th variable over $Q$ with normalized Lebesgue measure and put
$$
 D_Q(u)=\sum_{i=1}^n\|(1-P_i)u\|_2^2.
$$
With expectations in this conditional law define
$$
 b=\mathbb E S,\qquad
 D_*=\mathbb E\sum_i f(x_i)^2-\mathbb E(S-b)^2 .
$$
For any $\lambda\ge1$,
$$
 D_*\le C\lambda D_Q(u)+ C n\min(1,(n-1)_+/\lambda). \tag{7}
$$
For $n=0$ this is immediate. For $n=1$, $D_*=b^2\le4D_Q(u)$ by subtracting the zero matrix element on $P_1u$. Now suppose $n\ge2$ and $D_*>0$, so $\mathbb E(S-b)^2\le n$. Set $B_i=S-f(x_i)-b$. The identity
$$
 -D_*=\sum_i\langle u,f(x_i) B_i u\rangle
$$
uses $\mathbb E S(S-b)=\operatorname{Var}S$. Since $B_i$ is independent of the coordinate $x_i$ as a function, it commutes with $P_i$ and the matrix element with $P_i u$ on both sides vanishes. Subtracting this element bounds the absolute value of each summand by $2\|(1-P_i)u\|_2\|B_i u\|_2$. Also
$$
 \sum_i\|B_i u\|^2\le 2n\,\operatorname{Var} S+2\mathbb E\sum_i f(x_i)^2\le4n^2.
$$
Consequently $D_*\le4n\sqrt{D_Q(u)}$, and also $D_*\le n$. Young's inequality and $n^2\le2n(n-1)$ for $n\ge2$ give (7). On removing the conditioning the variance can only increase relative to its conditional average. Thus the unconditional deficit has the same upper bound averaged over the conditions. In particular the singleton estimate does not leave a spurious $1/\lambda$ cost per isolated electron.

## 4. A positive integral of mean-zero tests

Choose a bounded nonzero real radial function $f$ supported in the ball of radius $1/2$, with integral zero and $|f|\le1$, for example $1_{\{|x|<1/4\}}-1_{\{|x|<1/2\}}/8$. Write
$$
 c_f=\int_0^\infty (f*f)(t e_1)\,dt
 =\tfrac12\int_{\mathbb R^2}\left(\int_{\mathbb R} f(v,y)\,dv\right)^2dy>0 .
$$
Positivity for the example follows already on $1/4<|y|<1/2$. For $f_{z,r}(x)=f((x-z)/r)$, use the cube $Q_{z,r}$ of side $r$ centred at $z$. Radiality and the change of variable $t=|x-y|/r$ give
$$
 \int_0^\infty\int_{\mathbb R^3} f_{z,r}(x)f_{z,r}(y)
           \frac{dz}{r^3}\frac{dr}{r^2}
   =\frac{c_f}{|x-y|},\qquad x\ne y . \tag{8}
$$
The identity with $|f|$ shows absolute integrability against both the pair and direct densities when their Coulomb energies are finite. Therefore
$$
 -2 c_f\mathcal I
 =\int_0^\infty\int_{\mathbb R^3}
 \left[\mathbb E\sum_i f_{z,r}(x_i)^2-\operatorname{Var}\Big(\sum_i f_{z,r}(x_i)\Big)\right]
             \frac{dz}{r^3}\frac{dr}{r^2}.
$$
The bracket is kept together before integration. Apply (7) with these tests.

For the projection term, removing the conditional normalization and summing the choices of labels gives the sum of one-coordinate variances of $|\Psi|$ on $Q_{z,r}$ with the other variables integrated out. Each is the integral over $Q_{z,r}^2$ of a squared difference divided by $2r^3$. For fixed $x,y$ the centres have volume at most $r^3$ and $r\ge |x-y|_\infty$. Hence the integrated cost is at most $C\lambda \sum_i\mathcal E_i(|\Psi|)\le C\lambda T$, since $\int_{|x-y|_\infty}^\infty r^{-5}dr=|x-y|_\infty^{-4}/4$.

For the counting term distribute the cost among the $n$ electrons in the cube. Given one such electron, the others in the cube are within distance $\sqrt3 r$, and the measure $dz/r^3$ of possible centres is one. The total integrated counting cost is therefore at most $C\mathbb E\sum_i V_\lambda^{(i)}(x_i)$. By (6),
$$
 -\mathcal I\le C\big[\lambda+1+(q/\lambda)^{1/3}\big]T .
$$
Choose $\lambda=q^{1/4}$ to prove (1).

The same argument gives a useful separate check: without antisymmetry, use total mass at most $N$ in the global version of (5) and omit (4). The indirect cost is at most $C N^{1/4} T$. For fermions the large-occupancy argument replaces $N$ by $q$ even when $N$ is arbitrarily larger.
