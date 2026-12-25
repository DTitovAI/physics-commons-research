# A fixed linear response and unbounded second and third harmonics

## 1. Scope and answer

Consider the causal passive macroscopic class in PC-3610, including classical anharmonic media with reciprocal dissipative coupling. Fix total particle density, charge and mass, the **entire** on-site potential, the smallest and largest damping eigenvalues, and the entire scalar linear susceptibility. One sequence in this class satisfies, for every fixed $0<l<u<\infty$ and for both $j=2,3$,

$$
 \inf_{\omega\in[l,u]} |\chi^{(j)}_N(j\omega\,;\,\omega,\ldots,\omega)|\ \longrightarrow\ \infty.
$$

The rates are of order $\sqrt N$ and $N$, respectively. Thus even this list of fixed data does not give a finite band bound. The coefficients are derivatives at zero field in the convention below. There is no claim of arbitrarily large extracted power at fixed drive. The freedom used is the distribution of participation in the linear modes. This result concerns the negative alternative of the main question. Section 6 addresses specified notions of positive oscillator weights.

## 2. A passive medium at each spatial point

Use units with density, mass, charge magnitude and the polarization conversion factor one. Take the displacement coordinate along the force direction for a positive applied field. For each integer $N\ge3$, use $N$ populations each of density $1/N$. Equivalently, on the driven subspace there are only two populations, of densities $1/N$ and $1-1/N$. Write $\langle v\rangle=N^{-1}\sum_i v_i$ and use the real scalar product $\langle vw\rangle$ with componentwise multiplication. Let $\mathbf 1$ be the vector of ones and let $r$ have first entry $\sqrt{N-1}$ and all others $-1/\sqrt{N-1}$. Then
$$
 \langle r\rangle=0,\quad \langle r^2\rangle=1,\quad
 r^2=\mathbf1+m r,\quad m=\frac{N-2}{\sqrt{N-1}} .
$$

All particles have the same confining potential $V(x)=x^2/2+x^3/3+x^4/4$ with $V''\ge2/3$. Use the time-independent constitutive dynamics
$$
 \ddot x+\Gamma \dot x+x+x^2+x^3=\mathbf1 E(t),\qquad P=\langle x\rangle,
 \qquad \Gamma v=g v+d(\mathbf1\langle rv\rangle+r\langle v\rangle),
 \qquad g=1,\quad d=1/2. \tag{1}
$$

In the orthonormal basis $\mathbf1,r$ the damping block has diagonal $g$ and off-diagonal $d$. On the orthogonal complement it is $g I$. Even the individual entries of the full equal-population damping matrix are bounded, with off-diagonal entry $d(r_i+r_j)/N$. Positivity means positivity of dissipated work. It does not require each entry to be positive. One may implement the damping by the Rayleigh dissipation function $\langle v\Gamma v\rangle/2$. Both local forces and field coupling are fixed per particle. This is a spatially local scalar polarization law, which can also be placed on one Cartesian axis with independent passive responses on the other axes.

With real drive the energy per unit volume obeys
$$
 \frac{d}{dt}\left\langle\dot x^2/2+V(x)\right\rangle
 = E\dot P-\langle\dot x\,\Gamma\dot x\rangle
 \le E\dot P-\tfrac12\langle\dot x^2\rangle .
$$
This proves passivity for arbitrary drive from rest. Completing the square bounds the energy growth on finite intervals by an integral of $E^2$. Coercivity and local uniqueness give causal global forward dynamics for locally square-integrable drive. The density normalization in both the work and the readout prevents any gain merely from counting more particles.

## 3. Linear and nonlinear response

At complex frequency $z$ with convention $e^{-izt}$ set
$$
 G_c(z)=\frac1{1-z^2-icz},\quad R(z)=[(1-z^2)I-iz\Gamma]^{-1},\quad
 A(z)=\tfrac12(G_{g+d}+G_{g-d}),\qquad B(z)=\tfrac12(G_{g+d}-G_{g-d}).
$$
The arguments on the right are $z$. On $\mathbf1,r$ the matrix of $R$ has diagonal $A$ and off-diagonal $B$, and elsewhere it is $G_g I$. Thus $R(z)\mathbf1=A(z)+B(z)r$ and $\chi^{(1)}=A$ for every $N$. In particular the high-frequency coefficient $-1/z^2$ and linear absorption are fixed.

All linear poles are strictly in the lower half-plane. At each finite $N$ the retarded linear Green operator is convolution with an exponentially decaying kernel. On bounded continuous functions it has finite norm. The equation $x=G*(\mathbf1 E-x^2-x^3)$ with this kernel has a unique small solution analytic in sufficiently small bounded input by the analytic implicit function theorem (linearization of the residual in $x$ at zero is the identity). Equivalently contraction on a sufficiently small ball gives the causal solution. It is periodic for a periodic drive by uniqueness. No uniform analytic radius in $N$ is used.

For a real pump with positive-frequency amplitude $v$, take the coefficient of $v^j$ at $j\omega$, with no factorial. This highest harmonic at order $j$ only uses positive-frequency factors. Write $A_j=A(jz)$, $B_j=B(jz)$, $R_j=R(jz)$ and $q_j=R_j\mathbf1$. The displacement coefficients of orders 1, 2 and 3 are
$$
 q_1,\qquad -R_2 q_1^2,\qquad R_3(2 q_1 R_2 q_1^2-q_1^3).
$$
In particular the third order includes the cascade. Transposing through the average gives the harmonic susceptibilities
$$
 \chi_2=-\langle q_2 q_1^2\rangle,\qquad
 \chi_3=\langle q_3 q_1(2R_2-I)q_1^2\rangle . \tag{2}
$$
Use the bilinear continuation, with no complex conjugation, since the resolvent is complex symmetric. Conventional choices of factorial or real cosine amplitude multiply these expressions by fixed factors.

## 4. Uniform divergence on every compact positive band

Put $a=A_1,b=B_1$. In the two-dimensional basis the coordinates of $q_1^2$ and $q_3q_1$ are
$$
 s=a^2+b^2,\quad t=2ab+m b^2,\qquad
 p=A_3a+B_3b,\quad v'=A_3b+B_3a+m B_3 b .
$$
Therefore
$$
 \chi_2=-A_2s-B_2t,\qquad
 \chi_3=p[(2A_2-1)s+2B_2 t]+v'[2B_2s+(2A_2-1)t].
$$
These are polynomials of degree at most 1 and 2 in $m$ with coefficients independent of $N$. Uniformly on $[l,u]$,
$$
 \chi_2/m\longrightarrow -B_2 B_1^2,\qquad
 \chi_3/m^2\longrightarrow B_3 B_1^3(2A_2-1). \tag{3}
$$
Indeed all coefficients are continuous on that compact interval. For real $z>0$,
$$
 B(z)=\frac{i d z}{(1-z^2-igz)^2+d^2 z^2}\ne0,\qquad
 \operatorname{Im} G_c(z)=\frac{cz}{(1-z^2)^2+c^2z^2}>0\quad(c>0).
$$
Thus $\operatorname{Im} A_2>0$, so even the cascade cannot cancel the leading third harmonic. Each limit in (3) has strictly positive minimum modulus on the band. For all sufficiently large $N$ the corresponding normalized modulus exceeds half this minimum everywhere. This proves the assertion since $m/\sqrt N\to1$.

## 5. What controls the failure

Here is a sharp distinction within the family if $r$ may have any finite distribution of mean zero and variance one, using population weights for the averages. Equation (1), the energy law, the linear response and (2) still hold. If $r$ has bounded third absolute moment, Hölder bounds $|\chi_2|\le\|q_2\|_3\|q_1\|_3^2$. A bounded fourth moment gives
$$
 |\chi_3|\le\|q_3\|_4\|q_1\|_4^3(2\|R_2\|_{2\to2}+1)
$$
by Cauchy–Schwarz and Hölder. The resolvent norm is bounded on the band independently of the population weights by the fixed damping spectrum. These powers cannot be decreased.

To see this, for a proposed power $0<p_0<j+1$ choose $\max(2,p_0)<\beta<j+1$. Put mass $L^{-\beta}$ at $L$ and divide the remaining mass equally between $1,-1$. Subtract the mean and divide by the standard deviation, which tends to one. The resulting $r$ has uniformly bounded absolute moment of order $p_0$. Its third moment $m_3$ is asymptotic to $L^{3-\beta}$ and its fourth $m_4$ to $L^{4-\beta}$. For $j=2$ the only diverging term in (2) is $-B_2 B_1^2 m_3$. For $j=3$ decompose $r^2=\mathbf1+m_3r+w$ with $w$ orthogonal to $\mathbf1,r$. In the formula for $\chi_3$ in Section 4 replace $m$ by $m_3$ and add
$$
 B_3 B_1^3(2G_g(2z)-1)(m_4-1-m_3^2),
$$
because $R_2 w=G_g(2z)w$. Here $1+m_3^2=o(m_4)$ and the added coefficient has nonzero modulus throughout the band. This proves uniform divergence also in these tests. The missing control is local participation, even with a fixed spectral gap for the damping.

## 6. Causality, sum rules and the scope of positivity

For each $N$, (2) gives rational functions analytic in the upper half-plane with $\chi_j(-\bar z)=\overline{\chi_j(z)}$. At infinity $A(z)=-z^{-2}+O(z^{-3})$ and $B(z)=O(z^{-3})$. Thus
$$
 \chi_2(z)=1/(4z^6)+O_N(z^{-7}),\qquad
 \chi_3(z)=-1/(9z^8)+O_N(z^{-9}).
$$
These leading coefficients are fixed. Cauchy's formula and reflection give the causal dispersion representation
$$
 \chi_j(z)=\frac{2}{\pi}\int_0^\infty
 \frac{\xi\,\operatorname{Im}\chi_j(\xi)}{\xi^2-z^2}\,d\xi
 \quad(\operatorname{Im}z>0).
$$
In particular the boundary Kramers–Kronig relations in the varied frequency hold. The weights are signed. Multiplying by $y^2$ at $z=iy$ and sending $y$ to infinity gives zero total signed weight by dominated convergence, impossible for nonzero weights of one sign. The same monotone convergence argument rules out any positive undamped scalar measure up to an overall sign.

Even positive superpositions up to one global sign of products of ordinary scalar factors $1/(\Omega^2-c^2 z^2-i\gamma c z)$ with $\Omega,c>0,\ \gamma\ge0$ fail in general. Such a representation with finite static value has modulus at $iy$ no larger than at zero. Here $\chi_2(0)=-1$ and $\chi_3(0)=1$. At $z=i$, each $B_j<0$ and $2A_2<1$. The same polynomial leading terms as in (3) give unbounded modulus and reversed sign relative to the static values. This argument concerns scalar positive weights with the indicated kernels. It leaves room for operator-valued constraints, signed products or additional microscopic restrictions, including quantum selection rules. It does not assert unboundedness within a prescribed Hamiltonian class.
