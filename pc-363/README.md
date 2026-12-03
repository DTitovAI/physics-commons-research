# A thermodynamic lower bound on particle–hole truncation error for the static Fermi impurity

Denis Titov (DTitovAI). Partial result for Physics Commons PC-363. Units of energy below are the Fermi energy of the unperturbed gas.

## Result and scope

Consider an ideal spin-polarized three-dimensional Fermi gas in a Dirichlet ball of radius $R$, with an infinitely massive point impurity fixed at its centre. Use the attractive zero-range branch with scattering length $a<0$, or its unitary endpoint $a^{-1}=0$. Let $E_R^{(\le n)}$ be the infimum at fixed particle number over the complete span of configurations with at most $n$ holes in the *free* Fermi sea. Let $E_R$ be the unrestricted ground energy at that same particle number. Fix $k_F$, use $k_FR/\pi=N+1/4$, and put

$$d_n=\liminf_{N\to\infty}(E_R^{(\le n)}-E_R)/E_F.$$

For every fixed finite $n$ and nonzero scattering strength, $d_n>0$. In addition,

$$\liminf_{n\to\infty}\frac{\log d_n}{n}\ \geq\ -\frac{\pi^2}{\sin^2\delta(k_F)}.$$

At unitarity we obtain the following certified strict floors.

| Pair cap $n$ | Lower bound on $d_n$ |
|---:|---:|
| 0 | 0.189 |
| 1 | 0.001297 |
| 2 | 0.00000305 |
| 3 | 0.00000000720 |

These are one-sided bounds. For $n=0$ the exact unitary value is already elementary: the free sea is the only trial and the radial squared wave numbers give $\sum_{j=1}^N[j^2-(j-1/2)^2]/(N+1/4)^2\to1/2$. We include that certificate as a calibration. The thermodynamic limit precedes the limit in $n$. The static, fixed-centre ball is a specific realization of the endpoint in PC-363. The accuracy of the mobile, translation-invariant Chevy ansatz at comparable masses remains open here.

## 1. Deep occupied levels witness an energy penalty

Write $h$ for the interacting one-body operator, $\mu=E_F$, $P=1_{h\leq\mu}$, and $Q$ for the free one-body unoccupied projector. The free and interacting seas contain the same number of particles along the chosen sequence. Only the radial $s$ channel changes. Its free wave numbers are $m\pi/R$, and the interacting ones satisfy $k_jR+\delta(k_j)=j\pi$, where $\delta(k)=\arctan(k/(-1/a))$ and $\delta=\pi/2$ at unitarity. Both seas fill $N$ radial levels. All higher angular channels have identical occupations.

For the one-body density matrix $\Gamma$ of an arbitrary normalized capped state, $0\leq\Gamma\leq1$ and $\operatorname{Tr}(Q\Gamma)\leq n$. Let $P_\epsilon$ comprise only the interacting radial levels with energy $\leq\mu-\epsilon$. The variational energy excess obeys

$$\delta E=\operatorname{Tr}[(h-\mu)(\Gamma-P)]\geq\int_0^{E_F}\operatorname{Tr}[P_\epsilon(1-\Gamma)]\,d\epsilon.$$

This follows by summing the hole energies of the occupied orbitals, discarding nonnegative particle energies and all other angular channels. Put $A_\epsilon=\operatorname{Tr}(P_\epsilon Q)$. In Hilbert–Schmidt norm, split $QP_\epsilon=Q\Gamma P_\epsilon+Q(1-\Gamma)P_\epsilon$. The first term has norm at most $\sqrt{\operatorname{Tr}(Q\Gamma)}$ by $\Gamma^2\leq\Gamma$. The second is bounded by $\sqrt{\operatorname{Tr}[P_\epsilon(1-\Gamma)]}$ in the same way. Monotonicity of the hole count then gives $\delta E\geq\epsilon(\sqrt{A_\epsilon}-\sqrt n)_+^2$.

For $\epsilon=E_F(1-\alpha^2)$, $0<\alpha<1$, the limit of $A_\epsilon$ is the integral of the squared kernel

$$B(y,x)=\frac{\sin\delta(k_F x)}{\pi}\left(\frac{1}{y-x}+\frac{1}{y+x}\right),\qquad 0<x<\alpha,\ \ 1<y<\infty.$$

Indeed, integrating the two radial eigenvalue equations by parts gives the free/interacting overlap with numerator proportional to $q\sin\delta(k_j)$ and denominator $q^2-k_j^2$, $q=m\pi/R$. The radial normalization multiplies the result by $(1+\sin(2\delta(k_j))/(2k_jR))^{-1/2}$. It converges uniformly to one for fixed $a<0$ and equals one at unitarity. The mesh spacing in $x,y$ is asymptotic to $\pi/(k_FR)$; the bounded phase shifts displace the interacting mesh by at most half a mesh interval. At fixed $\alpha<1$ there is no diagonal singularity, and the squared-kernel tail above $y=Y$ is $O(1/Y)$ uniformly in volume. Integrating first in $y$ gives

$$A(\alpha)=\frac{1}{\pi^2}\int_0^\alpha\sin^2\delta(k_Fx)\left[\frac{1}{1-x}+\frac{1}{1+x}+\frac{1}{x}\log\frac{1+x}{1-x}\right]dx.$$

Hence $A(\alpha)=c_F\log(1/(1-\alpha))+O(1)$, $c_F=\sin^2\delta(k_F)/\pi^2$. For each fixed $n$ choose $\alpha<1$ with $A(\alpha)>n$. For the exponential estimate take $1-\alpha=\exp[-(1+\eta)n/c_F]$ at fixed $\eta>0$, apply the preceding bound after the volume limit, then send $\eta\downarrow0$.

## 2. A finite-mode Pauli bound yields the explicit constants

Choose $m=n+1$ orthonormal interacting orbitals $u_i$ in $\operatorname{ran}P_\epsilon$ and $m$ orthonormal free empty orbitals $v_i$ in $\operatorname{ran}Q$. Put $B_{ij}=\langle v_i,u_j\rangle$ and let $P_U,P_V$ project onto joint occupation of their respective sets. Then

$$P_U P_V P_U\ \geq\ |\det B|^2 P_U.$$

To see this, take singular-vector bases, so $v_i=s_i u_i+\sqrt{1-s_i^2}\,w_i$ with the required $w_i$ orthonormal in $U^\perp$. On compression to fully occupied $U$, the product of the $m$ number operators of $v_i$ compresses to the product of $s_i^2+(1-s_i^2)n_{w_i}$. A term removing one $u_i$ cannot replace it with a factor from any other pair. The bound follows by multiplication. For $s_i=1$ the corresponding factor is identity. Since filling all $v_i$ requires at least $n+1$ promotions, $P_{\rm cap}\leq1-P_V$. Thus $\|P_UP_{\rm cap}\|^2\leq1-|\det B|^2$. Every capped state has an expected number of holes in $P_\epsilon$ of at least $|\det B|^2$.

At unitarity use normalized constant wave packets on disjoint wave-number intervals. For a rational ratio $0<u<1$, take interacting endpoints $x_j=1-u^j$, $j=0,\ldots,m$. Use free endpoints $1,1+u^{m-1},\ldots,1+u,6$, omitting the interior endpoints for $m=1$. In a finite ball the packets are normalized equal-weight sums over the levels inside each interval. The individual overlaps equal $\pi^{-1}[(m'-j+1/2)^{-1}+(m'+j-1/2)^{-1}]$ for free index $m'$ and interacting index $j$. Their packet overlaps converge to the corresponding double integrals of the kernel divided by the square roots of the two interval lengths. A mixed primitive of the kernel without $1/\pi$ is

$$F(x,y)=(y+x)\log(y+x)-(y-x)\log(y-x).$$

For increasing cutoffs $\alpha_l$ and endpoint $\alpha_{L+1}=1$, the successive energy layers contribute at least $\sum_l(\alpha_{l+1}^2-\alpha_l^2)|\det B_l|^2$ in units of $E_F$. The supplied certificate uses $\alpha_l=1-u_l^m$ with the sixteen rational values of $u_l$ listed in the script. No cutoff equal to one is used to evaluate a determinant.

## Reproduction and literature

Run **python3 certify.py**. It encloses each logarithm by rational interval arithmetic using the positive atanh series after base-two range reduction, encloses the signed determinant, uses $\pi<355/113$, and asserts each displayed bound. **python3 crosscheck.py** independently tests the finite Fock-space inequality, wave packets and continuum trace (NumPy and SciPy). Both outputs are included.

Gebert gives the ground-state overlap asymptotics for the three-dimensional point perturbation. Gebert, Küttler, Müller and Otte develop spectral-projection methods for orthogonality. These provide context for the logarithm. Here the extra step is a bound on the **energy of the entire capped variational subspace**, including correlated trials, with certified constants. Related variational polaron energy asymptotics in two dimensions take a different limit. [Point perturbation](https://arxiv.org/abs/1503.03654) · [Spectral projections](https://arxiv.org/abs/1407.2512) · [Two-dimensional high-density problem](https://arxiv.org/abs/1807.06365) · [Polaron review](https://arxiv.org/abs/1404.3220)

Recent work derives a mass-dependent scaling law for quasiparticle weight. A separate static dipolar model exhibits a ground branch with two occupied bound states that a single particle–hole excitation misses. The inequality here persists for every fixed cap in a contact model without a negative-energy bound state. [Mass-gap model](https://arxiv.org/abs/2507.15957) · [Dipolar impurity](https://arxiv.org/abs/2610.40460)
