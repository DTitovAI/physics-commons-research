# Two electrons with a fixed point nucleus

**Claim (PC-90646).** For the Hamiltonian in [the question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090646/), there is no strict binding for $0<Z\le 9101/10000$, and there is strict binding for $Z\ge9111/10000$. Thus

$$
  0.9101\le Z_c\le 0.9111,\qquad E_2(0.85)=-0.36125 .
$$

All digits in the bounds are exact. The proof uses two finite integer certificates. The complete data and arithmetic are in [check.py](check.py), with [recorded output](checks.txt). The lower certificate tests a differential inequality on an unbounded domain, so the lower bound applies beyond any trial space.

## 1. Threshold and scaling

Use coordinates $x,y$ equal to the two position vectors multiplied by $Z$. Write $r=|x|$, $s=|y|$, $t=|x-y|$. Dividing the energy by $Z^2$ gives
$$
H_g=-\tfrac12(\Delta_x+\Delta_y)-1/r-1/s+g/t,\qquad g=1/Z.
$$
The bottom is nondecreasing in $g$ by comparison of forms. It is at most $-1/2$ by the cluster threshold in the problem. Alternatively, take the hydrogen ground state with a large smooth cutoff for one electron, then put a dilated normalized bump for the other on an annulus escaping to infinity. At fixed cutoff the second kinetic term and both interactions involving the remote electron vanish in the limit. Now remove the cutoff. It suffices to bound $H_g+1/2$ below by zero at $Z=0.9101$ and give one strictly negative test at $Z=0.9111$.

## 2. Lower bound from a positive function

First work away from $r s t=0$. On the ordered region $r\le s$ put
$$
 a=(r+s-t)/2,\quad b=(r-s+t)/2,\quad c=s-r,
 \qquad r=a+b,\quad s=a+b+c,\quad t=2b+c.
$$
The triangle inequalities give $a,b,c\ge0$. Use
$$
 \phi=e^{-r} F,\qquad F=P(a,b,c)/(A^m B^n),\qquad
 A=50+9c,\quad B=4+s,\quad (m,n)=(4,6).
$$
$P$ is the integer polynomial of degree 9 given by the 220 entries of the dictionary P in the script, keyed by powers of $a,b,c$. Reflect by exchanging $x,y$ on $s<r$. The traces agree. We certify the following three signs.

1. $P>0$ everywhere.
2. $(\partial_r-\partial_s)\phi\ge0$ on $r=s$, taken from $r\le s$, holding $t$ fixed.
3. $(H_g+1/2)\phi\ge0$ in the open ordered region.

For the second sign the outward normal of $r<s$ is $(x/r,-y/s)/\sqrt2$. Its action on $t$ vanishes on the wall, since $(r^2+t^2-s^2)/(2rt)=(s^2+t^2-r^2)/(2st)$ there. Thus both one-sided **outward** derivatives have nonnegative sign. For a smooth compactly supported test $u$ off the three collision sets, integration by parts over the two regions gives
$$
 \langle u,(H_g+1/2)u\rangle
 =\tfrac12\int\phi^2|\nabla(u/\phi)|^2
 +\sum_{\Omega}\int_\Omega (H_g+1/2)\phi\,|u|^2/\phi
 +\tfrac12\sum_\Omega\int_{\partial\Omega}(\partial_{\nu_\Omega}\phi)|u|^2/\phi .
$$
This uses only local positivity and piecewise smoothness, with no integrability condition on $\phi$ at infinity. Collinearity away from collisions creates no boundary in Cartesian space. The tests are dense in the form domain $H^1(\mathbb R^6)$. Indeed each excluded linear subspace has codimension three. Cutting a fixed smooth compact test off on a tube of radius $\eta$ around each costs $O(\eta)$ in squared gradient error by volume and a derivative bound $O(1/\eta)$. Coulomb forms are continuous under this approximation by the three-dimensional Hardy inequality and Cauchy–Schwarz, in relative coordinates for $1/t$. This proves the lower bound once the signs are checked.

## 3. Constructing the polynomials to test

With subscripts denoting partial derivatives in $r,s,t$ set $C_r=r^2+t^2-s^2$, $C_s=s^2+t^2-r^2$. The product and chain rules give
$$
\begin{aligned}
 e^r(H_g+1/2)\phi={}&(g/t-1/s)F+(1-1/r)F_r-F_s/s-2F_t/t\\
 &-\tfrac12(F_{rr}+F_{ss}+2F_{tt})
 -\tfrac{C_r}{2rt}(F_{rt}-F_t)-\tfrac{C_s}{2st}F_{st}.
\end{aligned}
$$
In particular $\nabla_x r\cdot\nabla_x t=C_r/(2rt)$, so differentiating the exponential contributes the extra first derivative in the penultimate term.

Let $D=AB$. Twice each coordinate derivative in the $a,b,c$ basis has vector $(1,1,-2)$, $(1,-1,2)$ or $(-1,1,0)$, respectively. Define
$$
 T_{i,k}H=D(2\partial_i H)-H[(m+k)B(2\partial_i A)+(n+k)A(2\partial_i B)] .
$$
Use $P_i=T_{i,0}P$ and $P_{ij}=T_{j,1}P_i$, the numerators of $2 F_i$ and $4 F_{ij}$ over $A^{m+1}B^{n+1}$ and $A^{m+2}B^{n+2}$. The wall polynomial is
$$ W=(P_r-P_s-2DP)|_{c=0} . $$
For $L=9101$, $K=10000$, the bulk polynomial is $R=8Lrst A^{m+2}B^{n+2}e^r(H_{K/L}+1/2)\phi$, explicitly
$$
\begin{aligned}
R={}&8(Krs-Lrt)PD^2+4LD[st(r-1)P_r-rt P_s-2rsP_t]\\
 &-Lrst(P_{rr}+P_{ss}+2P_{tt})
 -Ls C_r(P_{rt}-2DP_t)-Lr C_s P_{st}.
\end{aligned}
$$

## 4. Finite verification on the whole orthant

For a polynomial of total degree $d$ use $x'=b/r=X/(1+X)$ and $y'=c/s=Y/(1+Y)$. Thus a monomial of powers $i,j,k$ becomes
$$ s^{i+j+k}(1-x')^i(x')^j(1-y')^{i+j}(y')^k . $$
After multiplication by $(1+X)^d(1+Y)^d$ its angular part is
$X^j(1+X)^{d-i-j}Y^k(1+Y)^{d-i-j-k}$. Omit $Y$ for the wall. For successive half-unit endpoints
$$ 0,\ 1,\ 2,\ 4,\ 7,\ 11,\ 16,\ 26,\ 44,\ \infty $$
use $s=(u+vT)/(2(1+T))$ for finite adjacent entries $u,v$ and multiply by $2^d(1+T)^d$. For the last interval use $s=(44+T)/2$ and multiply by $2^d$. The new variables are nonnegative. Endpoints are covered by continuity. For $P$ strict positivity up to the edges follows from strict positivity of all the coefficients, including the endpoint powers in the finite patches and the constant radial layer in the last patch.

The functions forms and certify perform exactly these differentiations and binomial expansions. The numbers of positive and zero coefficients over all nine patches, followed by the minimum positive integer, are
- $P$ (degree 9) — 9000, 0, 11.
- $W$ (degree 10) — 1089, 0, 484.
- $R$ (degree 15) — 36318, 546, 330767712.

There are no negative coefficients. These are sufficient sign tests, with no sampling, rounding tolerance or outer cutoff.

## 5. Upper bound from a finite trial

Now use the full unordered space. An entry $(p,q,h,w)$ of U in the script contributes $w\exp[-(p r+q s+h t)/1000]$ to $\psi$. All 80 terms decay and are in the form domain. The list is invariant under exchanging $p,q$ with weights preserved.

For this section write $p_i,q_i,h_i$ for the exponents already divided by 1000. Substitute $r=a+b$, $s=a+c$, $t=b+c$ with $a,b,c\ge0$ (different from the ordered coordinates). The radial measure is $8\pi^2 rst\,dr\,ds\,dt=16\pi^2 rst\,da\,db\,dc$ by angular integration. For two terms use their summed exponential with rates
$$
 \lambda_a=p_i+p_j+q_i+q_j,\quad
 \lambda_b=p_i+p_j+h_i+h_j,\quad
 \lambda_c=q_i+q_j+h_i+h_j.
$$
Omitting the common $16\pi^2$ and multiplying both forms by four, the norm polynomial is $4rst$. By taking the dot products of gradients, the shifted energy polynomial is
$$
 2(1+p_ip_j+q_iq_j+2h_i h_j)rst
 +(p_i h_j+p_j h_i)s C_r+(q_i h_j+q_j h_i)r C_s
 +4(g rs-st-rt).
$$
Integrate each monomial by the product of $k!/\lambda^{k+1}$ in its three coordinates, then sum with weights $w_i w_j$. All denominators can be cleared simultaneously since the total polynomial degree is at most three. In upper the sixth power of the least common multiple of the integer rate numerators suffices after exponent denominators have been accounted for.

For $g=10000/9111$ the norm is positive and the shifted energy divided by the norm, multiplied by $10^{12}$, lies between $-6565564$ and $-6565563$. Thus the upper test is strictly binding. Combining the two signs proves the stated enclosure of width $1/1000$. This does not decide the value at the numerical critical charge or assert a threshold eigenfunction.
