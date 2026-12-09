# The three-electron comparison at smaller integer charges

The desired inequality is $D_3=E_2+E_4-2E_3>0$. A lower bound is needed on each even-particle energy and an upper bound on the three-particle energy. The estimates in this section establish $D_3>0$ for each integer $14\le Z\le20$. The [second-shell proof](second-shell.md) covers the entire integer tail from 21. For example $D_3(14)>0.070080$ hartree. This is a certified lower bound on the difference between successive binding energies.

### The two-electron lower bound

Use charge-one coordinates and $F_Z=Z(H_0+1)+1/u$ with $s=r_1+r_2$, $t=|r_1-r_2|$, $u=r_{12}$. The symmetric trial function is $e^{-s}p(s,t,u)$ times a spin singlet. The polynomial $p$ has degree at most three and only even powers of $t$. Up to a common constant the integration measure is $D\,ds\,dt\,du$, $D=u(s^2-t^2)$, on $0\le t\le u\le s$. The first excited min-max level of $F_Z$ is at least $3Z/8$. The free ground spin orbital pair is unique and the repulsion is positive. For a trial expectation $\mu<3Z/8$ and variance $v$, Temple's inequality gives $E_2\ge -Z^2+Z[\mu-v/(3Z/8-\mu)]$. This use of min-max includes the continuum.

To reproduce the variance, write $K=s^2-t^2$ and multiply the action on $p$ by $D e^s$. The numerator for $H_0+1$ is

$$
D(-p_{ss}-p_{tt}-p_{uu}+2p_s)-4su\,p_s+4tu\,p_t-2Kp_u
+2s(u^2-t^2)(p_u-p_{su})-2t(s^2-u^2)p_{tu}.
$$

The repulsion contributes $Kp$. These expressions follow by the chain rule for the two Cartesian Laplacians. The polynomial-exponential trials are in the operator domain, since the apparent radial cusp terms are locally square integrable in the original coordinates. The elementary moment of $s^a t^b u^c e^{-2s}$ with respect to $ds\,dt\,du$ is $(a+b+c+2)!/[2^{a+b+c+3}(b+1)(b+c+2)]$. To integrate the square of the residual numerator divide by $D$. The substitutions $u=sv$, $t=sw$ give the factorial radial factor $(a+b+c-1)!/2^{a+b+c}$ multiplied by

$$
\int_0^1 \frac{w^b}{1-w^2}\int_w^1 v^{\,c-1}\,dv\,dw .
$$

For $c=0$, expanding the denominator gives the sum of reciprocal odd squares beginning at $b+1$. For $c>0$, the inner integral is $(1-w^c)/c$. For even $c$ the quotient telescopes and for odd $c$ it reduces to rationals and $\log 2$. The replay encloses $\pi^2/8$ using Machin's identity and the alternating arctangent series. It bounds $\log 2$ by a rational series with its positive tail. [Hylleraas-coordinate implementation](helium.py)

### The three-electron upper bound

Take two opposite spins in a normalized orbital proportional to $e^{-ar}$ and a third electron in an $s$ orbital $v$ orthogonal to the first one. The latter is obtained by removing the core projection from $e^{-br}\sum_{j=0}^4 c_j(Zr)^j$. The certificate supplies all coefficients as rational numbers. The energy is the sum of the three one-body energies and the direct-minus-exchange contribution $J_{cc}+2J_{cv}-K_{cv}$ for normalized orbitals. For any pair of radial transition densities, integration of the Coulomb kernel over angles gives $1/\max(r,r')$. Splitting the radial integrals into two triangles evaluates every entry exactly. This gives a variational upper bound for the unrestricted energy. [Three-electron trial](lithium_trial.py)

### The four-electron lower bound

Use the positive pair comparison and Schur estimate from [the second-shell proof](second-shell.md). In the sector with exactly one electron outside $1s,2s,2p$, resolve its principal shell $k=3,\ldots,8$. With $h$ core holes the resulting excitation gap is $3h/8+1/8-1/(2k^2)$. All unexpanded one-external-orbital amplitudes have principal index at least nine or belong to the continuum. The external source is a sum of an internal orbital times a potential of an internal transition density, so only angular degrees through three occur. The real solid harmonics in the code span all $2\ell+1$ components at each such degree. For each spectator configuration the projected products use the exact hydrogenic normalization and two elementary radial integrals. The finite terms are subtracted from the exact original leakage matrix before the remaining bound is applied. [Shell projections](rydberg.py) · [Exact inputs](low.json) · [Replay](verify_low.py)
