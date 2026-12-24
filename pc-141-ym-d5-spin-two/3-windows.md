# 3. A positive mass measure in moving windows

Write $H_j(M)=\rho_j((0,M])$, $A_j=4\pi c_j$, $\kappa_j=A_j/120$. Thus
$$
\kappa_2=\frac{3}{320\pi b^2},\qquad \kappa_0=\frac{3}{160\pi b^2}.
$$
For each compact interval $0<s_-\le s\le s_+<\infty$ we claim
$$
M^{-5}H_j(sM)=\kappa_j s^5+o(1),
$$
uniformly on the interval. With the logarithmic input in part 1, the error is $O(1/\log\log M)$. Consequently for every $w=w(M)>0$ with $w\to0$ and $w\log\log M\to\infty$,
$$
\rho_j((M,M(1+w)])\sim5\kappa_j w M^5.
$$
The last assertion uses the rate. In particular both channels have weight in each such window for all sufficiently large $M$, even allowing pure point spectra. The two weights need not be carried by the same states. All logarithms of scales use fixed reference units.

## Proof with discontinuous cutoffs

Drop $j$. By part 2 the Laplace transform $L(r)$ equals $A r^{-5}(1+o(1))$. Under the rate assumption the relative error is $O((\log(1/r))^{-\gamma})$ for $\gamma=\alpha/7$. Push the measure $M^{-5}e^{-m/M}d\rho(m)$ to $t=e^{-m/M}$ in $[0,1]$, calling the result $\mu_M$. Its moment of degree $k$ is $M^{-5}L((k+1)/M)$. Compare with
$$
d\mu_*=\frac{A}{24}(-\log t)^4\,dt,\qquad
\int t^k d\mu_*=\frac A{(k+1)^5}.
$$
The moment errors for $0\le k\le2N$, $2N+1\le\sqrt M$, are uniformly $o(1)$ and, with rate, bounded by $C(\log M)^{-\gamma}$. The function to integrate is $f_x(t)=t^{-1}\mathbf1_{t\ge x}$ with $x=e^{-s}$, set to zero below $x$. Its integral against $\mu_*$ is $A s^5/120$ and against $\mu_M$ is the desired normalized count.

For completeness, one-sided polynomials with enough control on their monomial coefficients can be constructed as follows. On the circle put $t=(1+\cos\theta)/2$, and let $\pm\theta_x$ correspond to $x$. Use normalized Haar measure and write $d(u)$ for distance to zero modulo $2\pi$. For $N\ge2$ set
$$
F_N(u)=\frac{\sin^2(Nu/2)}{N\sin^2(u/2)},\qquad
J_N=\frac{F_N^2}{\int F_N^2},\qquad
B_N(u)=\frac{F_N(u)+\tfrac12 F_N(u+\pi/N)+\tfrac12 F_N(u-\pi/N)}{N}.
$$
Values at removable singularities are continuous. Squaring the geometric sum gives $\int F_N=1$. The elementary bound $F_N\le C N(1+Nd(u))^{-2}$ and the lower bound $F_N\ge cN$ for $d(u)\le1/N$ give $\int F_N^2\asymp N$. Hence $\int d(u)J_N(u)\,du/(2\pi)=O(1/N)$ and the $J_N$ probability outside distance $v$ is at most $C(1+Nv)^{-3}$. Also $0\le B_N\le2$, $\int B_N=2/N$, and
$$
B_N(u)\ge c(1+Nd(u))^{-2}.
$$
Indeed the two shifts replace the sine squared in the numerator by cosine squared, and each denominator sine is at most $(d(u)+\pi/N)/2$ in modulus.

Use the even trigonometric polynomials
$$
J_N*f_x\ \pm\ C\left(N^{-1}+B_N(\theta-\theta_x)+B_N(\theta+\theta_x)\right)
$$
where $f_x$ is pulled back to the circle. These sandwich $f_x$ including either endpoint convention. To see this, write it as the product of the indicator of the arc and $1/\max(t,x)$, uniformly bounded and Lipschitz because $x$ stays away from zero. Variation of the latter costs $O(1/N)$, and changing the indicator costs at most a constant times the tail beyond the nearer boundary. The preceding bounds give the sandwich even at the jump. The angular density of the model measure is bounded since $|\sin\theta|\,|\log t|^4$ is bounded. Thus the integrated difference of the two polynomials against the model is $O(1/N)$.

Each polynomial has sup norm $O(1)$, hence bounded cosine coefficients, and degree at most $2N$. In $t$, the monomial coefficient norm (sum of absolute values) of $T_k(2t-1)$ is at most $7^k$ by the Chebyshev recursion, starting with $1,2t-1$. The norm of either sandwich polynomial is therefore $O(7^{2N})$. Positivity allows integration of the two bounds against $\mu_M$ irrespective of atoms. First take $M\to\infty$ at fixed $N$ and then $N\to\infty$ for the rate-free result. With rate the total error is at most
$$
C\left(N^{-1}+7^{2N}(\log M)^{-\gamma}\right).
$$
Take $N=\lfloor\eta\log\log M\rfloor$ with $0<2\eta\log 7<\gamma$. Subtract the estimates at $s=1+w$ and $s=1$ and expand $(1+w)^5$ to obtain the window assertion.

## Limits of inference

An atom at $M$ has weight $O(M^5/\log\log M)$ under the rate hypothesis, by using the two endpoint conventions. A positive measure on integers with weights $\kappa(k^5-(k-1)^5)$ has the same leading Laplace law with relative error $O(r)$ by rounding the continuous model up to the next integer. Changing a bounded amount of low-mass weight also preserves the leading law and logarithmic estimate. Thus this part alone gives neither absolute continuity nor an infrared gap. These comparison measures test the inference from a Laplace law, without claiming examples of Yang–Mills fields.
