# Momentum concentration without an assumed tail during the drive

Write $D=\sum_i p_i^2/(2I)$, $V=-J\sum_i\cos(\theta_i-\theta_{i+1})$, $F=-\nabla V$ on a periodic chain of $L$ sites. Bonds are counted as in $V$, including both copies for $L=2$. Take $I>0$. A step of length $T=2\pi/\omega$ is
$$
 \theta'=\theta+T p/I,\qquad p'=p+T F(\theta').
$$
In particular $|F_i|\le 2|J|$. Initially the $p_i$ are independent centered normals of variance $I/\beta$ under the Gibbs law for $D+V$, $\beta>0$. The estimates below in fact use only the one-site Gaussian moment bounds and no independence of angles. Constants may depend on $I,J,\beta$.

Set $B=(1+\tau)^{1/3}$, $Z=\omega/B\ge(\log\omega)^{12}$, $m=\lfloor Z^{1/6}\rfloor$, $Q=\lceil(m+10)\log\omega\rceil$. We take $\omega$ sufficiently large. For any integer $q\ge3$ set $s_q=a q$ with a fixed sufficiently large $a\ge1$,
$$
 X_i=(s_q^2+p_i^2)^{1/2},\qquad f(x)=(s_q^2+x^2)^{q/2}.
$$
In the estimates the exponent on $X$ can change while the shift is held fixed. Write $M_r(s)$ for the expected site average of $(s^2+p_i^2)^{r/2}$. Choose $R=I/(8T)$. For $q\le Q$ we have $s_q\le R$.

## 1. Correction along the exact drift

For a bond let $\phi=\theta_i-\theta_j$, $\delta=T(p_i-p_j)/I$, and let $\chi$ be a real Lipschitz cutoff equal to one on $[-1/2,1/2]$, linear to zero at $\pm1$ and zero beyond. Define
$$
 \psi(\delta)=\chi(\delta)\frac{i\delta}{1-e^{-i\delta}},\qquad
 D_f(x,y)=\int_0^1 f''(y+u(x-y))\,du .
$$
Use $\psi(0)=1$ and the zero extension. It is bounded and Lipschitz. Define the corrected extensive moment by
$$
 G_q=\sum_i f(p_i)+\sum_{(i,j)} C_{ij},\qquad
 C_{ij}=-I J D_f(p_i,p_j)\,\mathrm{Re}(\psi(\delta)e^{i\phi}).
$$
During the drift, $C_{ij}$ changes by
$$
 TJ\chi(\delta)\,(f'(p_i)-f'(p_j))\sin(\phi+\delta).
$$
This follows by multiplication by $e^{i\delta}-1$ and $D_f(x,y)(x-y)=f'(x)-f'(y)$. The change cancels the first-order kick of the corresponding bare moment whenever both input momenta have modulus $\le R$. In particular the identity is regular when they are equal.

For $r=1,2,3$, $|f^{(r)}(x)|\le C q^r(s_q^2+x^2)^{(q-r)/2}$ by differentiation. Thus $|C_{ij}|\le C q^2 X^{q-2}$ with $X=\max(X_i,X_j)$, and
$$
 \tfrac12\sum_i X_i^q\le G_q\le\tfrac32\sum_i X_i^q \tag{1}
$$
for sufficiently large $a$. During the kick, the increment of $C_{ij}$ is bounded by $C T(q^3 X^{q-3}+T q^2 X^{q-2})$: use the derivative of $D_f$, the Lipschitz factor of $\psi$ and the bounded force. Shifting either momentum by $O(T)$ costs at most $\exp(C q T/s_q)$ in these powers. The quadratic remainder for the bare kick at $i$ is at most $C T^2 q^2 X_i^{q-2}$. On low inputs $T X\le C$. On high inputs keep the uncancelled term and use $X\ge1$, $T\le1$. Altogether
$$
 |G_q'-G_q|\le C T q^3 \sum_i
 \left(X_i^{q-3}+\mathbf 1_{|p_i|>R}\,X_i^q\right). \tag{2}
$$
For a high bond the larger $X$ occurs at a high site. This justifies the one-site indicators in (2). The gain of **three** powers on low inputs is a discrete drift identity. Merely bounding the impulse would give only one.

## 2. First crossing on a finite dependence interval

Fix a site and any step $nT\le\tau$. One step uses data at distance at most one. One can therefore compute that site by evolving a ring of length $l=\min(L,2n+3)$ using the corresponding initial interval centered there, or the entire ring when shorter. If cut, use the induced initial law without changing angles or reweighting endpoints. No independence between the initial interval and its exterior is needed.

Stop that ring at the first step when any momentum exceeds $R$ in modulus, including step zero. Up to and including the crossing step, (1)–(2) and the power mean inequality give for $Y=G_Q/l$
$$
 Y'\le Y+C T Q^3 Y^{1-3/Q}.
$$
Freeze after crossing. Concavity of $Y^{3/Q}$ gives $(Y')^{3/Q}\le Y^{3/Q}+C T Q^2$. Hence
$$
 \left(\mathbb E Y_{\rm stopped}\right)^{1/Q}
 \le \left((\mathbb E Y_0)^{3/Q}+C Q^2\tau\right)^{1/3}\le C Q B.
$$
The first inequality uses Minkowski with exponent $Q/3$, and the second uses the initial Gaussian bound. The event that the chosen full site is high at the chosen step requires a crossing on this ring. Markov's inequality at the stopped state gives
$$
 \Pr\{|p_i(nT)|>R\}\le 2l(C Q B/R)^Q. \tag{3}
$$
Since $l\le C(1+\omega\tau)$ and $Q\le C Z^{1/4}$, this is at most $\exp[-Q\log Z/2]$ for large frequency. This argument never takes a maximum over an unbounded number of sites.

## 3. Moments in the true chain

Without any stopping we have $|p_i(nT)|\le|p_i(0)|+2|J|\tau$. Thus for $3\le q\le m+4$ Cauchy–Schwarz and (3) imply
$$
 \mathbb E[\mathbf 1_{|p_i|>R} X_i^q]\le
 (C(q+1+\tau))^q e^{-Q\log Z/4}\le e^{-Q}. \tag{4}
$$
Indeed $q\log(C(q+1+\tau))\le C(m+10)\log\omega$ while $Q\log Z$ exceeds this by an unbounded factor.

Set $E=1+\sup_{nT\le\tau} M_2(1;nT)$. For every step in this interval,
$$
 M_q(s_q;nT)\le (C q^3)^q E B^{q-2},\qquad 2\le q\le m+4 . \tag{5}
$$
To see this, telescope (2) in expectation using (1) and (4). The right side before induction is bounded by
$$
 (C q)^q+C q^3\tau(\sup M_{q-3}(s_q)+e^{-Q}).
$$
First take $q=5$ to get $C E B^3$ since $s_5$ is fixed, then interpolate the powers 3 and 4 between 2 and 5 under the joint site and probability average. The fixed shifts are comparable. For $q\ge6$, $M_{q-3}(s_q)\le e^3 M_{q-3}(s_{q-3})$. Apply induction, using $\tau\le B^3$ and increasing $C$ once to dominate the factor $C q^3$ in the recurrence. During partial drifts momenta are unchanged and partial kicks shift by $O(T)$, so (5) with a fixed enlargement of $C$ also holds at every intermediate state of a step ending in the interval.
