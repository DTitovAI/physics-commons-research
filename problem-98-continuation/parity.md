# What a lower-energy state would require at 0.63

Use $D=\sum_i Q_i$ for the number of spin-one dimers. At fixed interlayer coupling $h=9/100$, write $H(x)-E_D=A_x+xB$. The operator $A_x=D+xV_0+hW$ preserves the triplet pattern. The in-plane diagonal exchange $V_0$ contributes one half of the spin-one dot product on each occupied planar pair. The vertical exchange $W$ contributes the whole dot product. The remaining operator $B$ changes the triplet parity.

Suppose a full-space certificate proves $H(g)-E_D\succeq\kappa D$, with $g<G=63/100$ and $\kappa>0$. For any state, let $\psi_+$ and $\psi_-$ denote the even and odd parts of a purification, with all physical operators acting as the identity on the auxiliary system. Define
$$
a_\pm=\langle\psi_\pm,(A_g-\kappa D)\psi_\pm\rangle .
$$
These nonnegative weights depend only on the physical density operator. Positivity of the restriction of $H(g)-E_D-\kappa D$ to the two components gives
$$
g|\langle\psi_+,B\psi_-\rangle|\leq\sqrt{a_+a_-}.
$$
Set $r=2\sqrt{a_+a_-}/(a_++a_-)$ when the denominator is positive. The target energy above $E_D$ is at least the expectation of $A_G-s(A_g-\kappa D)$ for $s=rG/g$.

For $k/2\geq\ell\geq0$, angular-momentum addition gives
$$
kV_0+\ell W\succeq-(5k/4+\ell)D.
$$
To see this, fix a triplet pattern. For each occupied center, couple its spin one to all its neighbors with weight $\ell$, then to its four planar neighbors with weight $k/2-\ell$. The minimum coupling to a bath of at most $m$ spin-one sites is at least $-(m+1)$. Sum over all occupied centers and divide by two to account for each link. With $k=G-sg$ and $\ell=(1-s)h$, the ordering holds for $0\leq s\leq1$. The target energy above $E_D$ is therefore at least
$$
[(1-h-5G/4)-s(1-h-5g/4-\kappa)]\langle D\rangle .
$$
Every state with energy strictly below $E_D$ must consequently have
$$
r>r_0=\frac{g(1-h-5G/4)}{G(1-h-5g/4-\kappa)} .
$$
The certificates used here have $0<r_0<g/G$. The argument only requires $s\leq1$ under the supposition $r\leq r_0$. If both weights vanish, the interference vanishes and the diagonal energy is nonnegative. Equivalently, each parity must carry more than $(1-\sqrt{1-r_0^2})/2$ of $a_++a_-$. This applies to arbitrary pure or mixed states, including arbitrarily large connected triplet regions. The two weights measure diagonal excitation energy. The usual probabilities of the two parities can take different values.

## Exact continuation of the unrestricted bound

On every vertical bond $T_i\cdot T_j\preceq(Q_i+Q_j)/2$ by angular-momentum addition. Summation gives $W\preceq D$ and $H(0)-E_D\preceq(1+h)D$. For $x\geq g$, linearity gives
$$
H(x)-E_D\succeq[(x/g)\kappa-(x/g-1)(1+h)]D .
$$
This proves the singlet-product ground state through $x=g(1+h)/(1+h-\kappa)$ and a positive gap below that endpoint. For $0\leq x\leq g$, interpolate with the lower bound $H(0)-E_D\succeq(1-2h)D$.

[Model and full-space certificate construction](../problem-98-mixed/proof.md) · [Triplet matrix elements and diagonal spin bound](../problem-98-sparse-dimers/proof.md) · [Exact rational evaluations](margins.py)

## Independent local phase flips

For each dimer independently apply $I-2Q_i$ with probability $13/100$ and the identity otherwise. The input can be any many-dimer state. The channel preserves $D$, all exchange terms diagonal in the local triplet pattern, and the singlet-product energy. Each term in $B$ changes the occupation of exactly one dimer and preserves the occupation of its source. Its expectation is therefore multiplied by $\lambda=1-2(13/100)=37/50$.

Take $g=301/500$ and use just $H(g)-E_D\succeq0$. Set $s=G\lambda/g$. The adjoint channel applied to $H(G)-E_D$ splits into $s[H(g)-E_D]+A_G-s A_g$. The positive residual planar and vertical weights satisfy $(G-sg)/2\ge(1-s)h$. The spin-star bound above gives, for every input $\rho$ and every even box of sides at least four,
$$
{\rm tr}\,[\Phi(\rho)(H(G)-E_D)]\ \ge\
\left(1-h-5G/4-s(1-h-5g/4)\right){\rm tr}\,[\rho D]
=\frac{91}{172000}{\rm tr}\,[\rho D] .
$$
This is an exact finite-volume statement about states after the specified phase-noise channel. The Hamiltonian in the final expectation has the original target coupling.
