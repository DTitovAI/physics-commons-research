# The localized estimate completing the lower bound

Continuation of [the argument through (3)](proof.md). Write $\ell=ch$. We will bound (3) by $C h\ell^2+o_h(c^2)$ with $C$ independent of $h$.

## 5. A signed family of queries

Use a smooth compactly supported odd function $\rho$ on the line in $[-12,12]$, between zero and one on the positive half-line and equal to one on $[1/10,8]$. In the plane $n^\perp$ put $A_n(\omega)=\chi((\omega\cdot Z)/h)$ on its unit circle, with a smooth even cutoff $0\le\chi\le1$, equal to one on $[-2,2]$ and zero outside $[-3,3]$.

There is an even signed density $D_n$ on this plane satisfying
$$
 \int D_n(q)\operatorname{sgn}(t+q\cdot\omega)\,dq=\rho(t) A_n(\omega),
 \qquad |D_n(q)|\le C_h(1+|q|)^{-4}. \tag{4}
$$
Use Fourier transform with phase $e^{-i q\cdot \xi}$. Prescribe
$\widehat D_n(\xi)=\widehat{\rho'}(|\xi|)A_n(\xi/|\xi|)/2$ away from zero and zero at zero. The symbol is real and even. The radial factor vanishes to order at least two at zero, by evenness and zero integral, and is rapidly decreasing with all derivatives at infinity. To see the decay bound, use a smooth partition into annuli of radii $r=2^{-j}\le1$ near zero. After rescaling each annulus to fixed size the symbol and its first six derivatives are $O_h(r^2)$ uniformly in $n$. Its inverse transform is bounded by $C_h r^4(1+r|q|)^{-6}$ by integration by parts. Sum on either side of $r=1/|q|$ and include the rapidly decreasing high-frequency part. In particular $D_n$ is integrable. Its projection in direction $\omega$ has density $A_n(\omega)\rho'/2$ by the Fourier transform on that line. Integrating the sign gives (4), including at zero. Measurable orthonormal frames suffice, or the construction can be used intrinsically.

At a row $x,a$ take $n=n_a$ and
$$
 y(q)=(n+\ell q)/\sqrt{1+\ell^2|q|^2}.
$$
For a table $g$ integrate $(g(y(q))-g(-y(q)))/2$ against $D_n$. Multiply by the indicator of outcome $a$ and sum over $a$ using its own $n_a$. Let $I$ be the expectation including uniform $x$. The output is evaluated at hypothetical Bob queries after averaging the chosen table, which is legitimate because Alice's choice cannot depend on Bob's input. For a fixed query and outcome, the error of an outcome-weighted sign moment is at most twice the joint total variation. By (2) the difference between $I$ and its quantum target is $o_h(c^2)$. Indeed at fixed radius $|q|$ we use the radial majorant in (4), integrate the azimuth uniformly, then integrate over $x$. Each query distribution has bounded sphere density as in Section 3. Finally integrate the radial majorant. This works even when $e$ is large on a small set of Bob directions.

## 6. Upper estimate from the target

For fixed $x,a$ the quantum outcome-weighted mean can be evaluated using a centered table distributed with subdensity $4p_a(n\cdot w)_+$ relative to $\sigma$, by Section 2. Put
$$
 d_0=n\cdot w,\qquad v=w-d_0 n,\qquad \omega=v/|v|.
$$
For this table the integral is exactly $A_n(\omega)\rho(d_0/(\ell|v|))$ by (4). Poles with $v=0$ are null. The integrand is at most one and vanishes on the positive hemisphere unless $0\le d_0\le12\ell$ and $|w_z|\le 3h+12\ell\le4h$ for small $c$. The bound by one here is independent of the norm of the signed density. With $w$ fixed, the bounded sphere density of $n_a$ gives
$\int (d_0)_+{\bf1}_{d_0\le12\ell}d\sigma(x)\le C\ell^2$.
Integrating $w$ in the indicated band and summing outcomes proves
$$
 I\le C h\ell^2+o_h(c^2) . \tag{5}
$$

## 7. Lower estimate from the protocol

For a selected affine table the folded sign integral uses the two signs
$$
 \operatorname{sgn}\big(d_0+\ell q\cdot v\ \pm\ \tau\sqrt{1+\ell^2|q|^2}\big)
$$
with equal weights. Ties cost nothing in this integral because the sphere queries have densities. Replace the square root by one in both signs. **This step is estimated on average over Alice's inputs and before conditioning on selection.** For each fixed seed and offered slot discard the selection indicator in the absolute error and sum over the two hypothetical outcomes. Write $R=|q|$, $M=\sqrt{1+\ell^2R^2}$. A sign change requires
$$
 |(n+\ell q)\cdot w\pm\tau|\le|\tau|(M-1).
$$
At fixed $R$ with uniform azimuth, the direction $(n+\ell q)/M$ has bounded density under uniform $x$. Its projection onto fixed $w$ has bounded density on $[-1,1]$. The indicator therefore costs at most $C|\tau|(M-1)/M$ after this averaging. The same bound applies at the endpoints of the interval. The radial majorant in (4) and the mean threshold bound in Section 3 give total error
$$
 O_h(c)\int_0^\infty \frac{R\,\min(\ell^2 R^2,1)}{(1+R)^4}\,dR
 =O_h(c\ell^2(1+|\log\ell|))=o_h(c^2).
$$
This use of the offered law avoids any independence assumption on the selected normal and $x$.

After the replacement the folded integral becomes
$$
 \tfrac12 A_n(\omega)\left[
   \rho\left(\frac{d_0+\tau}{\ell|v|}\right)
   +\rho\left(\frac{d_0-\tau}{\ell|v|}\right)\right].
$$
The set $v=0$ is null by integration in $x$ for each offered normal. This expression is bounded below by zero on usable winners and by $-1$ otherwise. On the event (3), $|\omega\cdot Z|\le(h+2\ell)/\sqrt{1-4\ell^2}\le2h$. The larger argument is between $1/8$ and $4/\sqrt{1-4\ell^2}\le8$, so the expression is at least $1/2$. Unusable winners have probability $o(c^2)$. Hence (3) implies
$$
 I\ge c^2h^2 b/(32\pi)-o_h(c^2).
$$
Divide by $c^2$, use (5), and take the sequence limit at fixed small $h$. We would have $h^{2/3}=b\le32\pi C h$ for every such $h$, a contradiction. This proves the strictly positive lower limit in (1), including the additive approximation cost $d$.

The argument uses the geometry of two approximate caps. For general tables far from caps the nonnegative expression in Section 7 is unavailable. No finite inequality separating the unrestricted model follows.
