# 5. The joint covariance estimate

Let $N=\lfloor\beta^{1/7}\rfloor$ and suppose $8\le L\le N$. Then $rN^{3/2}\le N^{-2}$. Keep the two centers, their separation $t$ and common frame from (17). Use $f_i$ to denote the translated $\phi_L$ in the chosen orientation at either center, allowing repeated labels. Put $X_i=F^{a_i}(f_i)$.

## 5.1. A finite-scale integration formula

For the insertion at $y_i$ set
$$
 h_i=\tau_{y_i}(k_N-k_L)e^{ij},\quad
 g_i=d^*h_i,\quad l_i=dh_i,\quad f_i^{(N)}=\tau_{y_i}\phi_N e^{ij}.
$$
Here $ij$ in the slot label denotes the fixed orientation, independent of the insertion index. Then $dg_i+d^*l_i=f_i-f_i^{(N)}$. Their support lies within $O(N)$ of the root. The first derivative kernels vanish in the inner cube up to one lattice spacing and are bounded by $C(L+|x-y_i|)^{-3}$. Also $\|dg_i\|_\infty\le C L^{-4}$. By (7) and (11),
$$
 X_i=V_{g_i}+\epsilon_i,\qquad
 \|\epsilon_i\|_4\le C\big(N^{-2}+rN^{3/2}\big)\le C N^{-2}. \tag{18}
$$
The score uses color $a_i$. The second shell is measured in the common frame, allowed by (11) because its center lies within $O(N)$ of the root.

The terms $X_j$ use paths of length $O(L)$ and have $\|X_j\|_4\le C L^{-2}$. Equation (8) gives
$$
 \|D_{g_i} X_j-\delta_{a_i a_j}\langle dg_i,f_j\rangle\|_2
          \le C r(\sqrt L\,L^{-3}+L\,L^{-3})
          \le C N^{-2}L^{-2}. \tag{19}
$$
Use the orthogonal Fourier projection $\Pi=dd^*\mathcal L^{-1}$ on square summable two-forms, defined almost everywhere by its multiplier. Its norm is at most one by the cubical identity and $d^2=0$. Set
$$
           K_{ij}=\delta_{a_i a_j}\langle\Pi f_i,f_j\rangle .
$$
Since $dg_i=\Pi(f_i-f_i^{(N)})$, Cauchy–Schwarz and $\|f_i^{(N)}\|_{\ell^2}\le C N^{-2}$ show that the deterministic part of (19) differs from $K_{ij}$ by at most $C N^{-2}L^{-2}$. In particular $|K_{ij}|\le C L^{-4}$.

Apply (5) to one other field, then to a product of three. Use (18) by Hölder and (19) against either a constant or a product of two fields. This proves
$$
 \begin{aligned}
 \mathbb E X_1 X_2&= K_{12}+O(N^{-2} L^{-2}),\\
 \mathbb E X_1 X_2 X_3 X_4
   &= K_{12}K_{34}+K_{13}K_{24}+K_{14}K_{23}
                         +O(N^{-2} L^{-6}).
 \end{aligned} \tag{20}
$$
In the second line each pair left after differentiation is evaluated by the first line. There are just three terms. This comparison is valid at coincidences. It requires no Gaussian assumption on the law.

## 5.2. Why the cross coefficient is exact

For the two **distinct** centers and a common color the projected kernel between the shells is exactly the unsmoothed projected kernel between the two original faces. Indeed $f_i=\delta_{p_i}-\mathcal L(\tau_{y_i}k_L e^{ij})$. Each correction at one end becomes a compactly supported $dd^*$ applied to that cutoff kernel, since $\Pi\mathcal L=dd^*$. Its support misses the other shell and its center. Move the projection to the other side to remove the second correction. Denote this scalar by $K(y-z)$. Combining (20) in the covariance of squared norms cancels the internal pairing. Both crossing pairings require equal colors. The three equal colors therefore give
$$
 \operatorname{Cov}(A_p,A_q)=\tfrac32 K(y-z)^2+
 O\big(L^{-8}[(L/N)^2+rL^{7/2}]\big).
$$
Since $rN^{7/2}\le1$ and $L\asymp t$, for $64\le t\le N$ the error is $O(t^{-6}N^{-2})$. All constants are uniform in the state. Up to this point the argument also permits arbitrary displacements in the indicated range for parallel squares. The leading term can vanish for some directions.

## 5.3. Time axis and the order of limits

Return to the fixed spatial 12 face at time zero and its translate at time $t$. The covariance of $A_p$ is $\beta^2 C_b(t)$, with $C_b$ the covariance of the normalized real plaquette. Write $K(t)$ for the axial coefficient. With $a_j=4\sin^2(k_j/2)$ the 12-to-12 multiplier is $(a_1+a_2)/\sum_{j=0}^3 a_j$, by the definitions of $d,d^*$. Put $v^2=\sum_{j=1}^3 a_j$ and $\omega=2\operatorname{arsinh}(v/2)$. Summation of the geometric Fourier series in the time direction yields
$$
 K(t)=\int_{[-\pi,\pi]^3}\frac{a_1+a_2}{2\sinh\omega}e^{-|t|\omega}
                         \frac{d^3k}{(2\pi)^3}.
$$
Here $2\cosh\omega=2+v^2$. This is the same kernel as in [Yu, issue 4594, section 7](https://github.com/OpenRSI-Foundation/physics-commons/issues/4594). Its leading term is
$$
                    K(t)=\frac{1}{\pi^2 t^4}+O(t^{-6}).
$$
Indeed $\omega=|k|+O(|k|^3)$ near zero and the amplitude equals $(k_1^2+k_2^2)/(2|k|)+O(|k|^3)$. The exponential error is at most $Ct|k|^3 e^{-ct|k|}$ on a sufficiently small ball and the outside contribution is exponentially small. The spherical mean of the leading amplitude is $|k|/3$. Integrating gives the stated constant and error.

In particular
$$
 \boxed{\displaystyle
 t^8\beta^2 C_b(t)=\frac{3}{2\pi^4}
            +O\left(t^{-2}+(t/N)^2\right),\qquad 64\le t\le N.} \tag{21}
$$
This gives a simultaneous limit for every $t\to\infty$ with $t=o(\beta^{1/7})$. The leading coefficient was already obtained in the iterated limit in issue 4594. It is the uniform range and error estimate that are at issue here.

[Spectral windows and mass](6-spectrum.md)
