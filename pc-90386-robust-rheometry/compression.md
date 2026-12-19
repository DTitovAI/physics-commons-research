# Transport from one sliding window to arbitrary survivors

Use the notation of [proof.md](proof.md). Put $a=5.36932$, $b=9.89897$, $D=b-a$, $w=D/2$,
$$
 Q(x)=x+\epsilon(x-a)(b-x),\qquad \epsilon=0.00223 .
$$
On $[a,b]$ it is increasing and concave, with $0.989<Q'<1.011$. Send the uniform probability $dx/D$ through $t=Q(x)$, then $y=t^{-2}$. We use the larger kernel $-\log|y-z|$ in the lower bound.

**Lemma.** For each $c\in[a,a+w]$, suppose a measure $\lambda_c$ dominated by $ds/D$ on $[0,w]$ has positive mass and a density continuous in $c$ in $L^1$. In the coordinates $T_s=Q(c+s)$ suppose it gives
$$
 \int 2\log T_s\,d\lambda_c(s)\ge v,\qquad
 \int -\log|T_r^{-2}-T_s^{-2}|\,d\lambda_c(s)\le1\quad(0\le r\le w).
$$
Then any retained half of the proposed probability, including any fractional thinning, dominates a measure with objective at least $v$ and potential at most one on its support.

## Choosing a window

In the original $x$ variable the retained half has quantile $X(s)$ with mass parameter $ds/D$ on $[0,w]$. Since the retained density is at most $1/D$, $X(s)-s$ is nondecreasing between $a$ and $a+w$. Monotone representatives suffice at jumps. With $\widehat T_s=Q(X(s))$ write
$$
 h_s=X(s)-c-s,\qquad \delta_s=\log\widehat T_s-\log T_s .
$$
Choose $c$ so that $\int\delta_s\,d\lambda_c=0$. The integrals are continuous in $c$ by hypothesis, nonnegative at the left endpoint and nonpositive at the right. Push $\lambda_c$ forward using the retained quantile. It is dominated by the survivors and its objective is unchanged. It remains to control its potential. Write $E$ for expectation with respect to $\lambda_c$ divided by its mass.

## Potential comparison

Fix $r$ and write
$$
 G=E\log(1+|h_r-h_s|/|r-s|).
$$
The diagonal has zero mass and the logarithm is integrable by the density bound. The kernel factors as
$$
 -\log|T_r^{-2}-T_s^{-2}|=
  2\log T_r+2\log T_s-\log(T_r+T_s)-\log|r-s|
       -\log(1+\epsilon(a+b-2c-r-s)).
$$
For the transported variables the distance term has expected change $-G$, by monotonicity of $h$. For the sum term, first change $T_r$, keeping $T_s$ fixed. Including $2\log T_r$, the derivative in $\log T_r$ lies between 1 and $2-a/(a+b)<1.65$. Next change $T_s$. Its $2\log T_s$ has zero mean change. The concave function $z\mapsto-\log(\widehat T_r+e^z)$ gives an expected increment at most
$$
 E[-T_s\delta_s/(\widehat T_r+T_s)]\le0 .
$$
The multiplier decreases with $s$ while the signs of $\delta_s$ pass at most once from minus to plus and $E\delta_s=0$.

The last term of the factorization has mean change bounded above by
$$
 \frac{\epsilon}{0.989}(|h_r|+E|h_s|)
 \le 0.024(|\delta_r|+E|\delta_s|),
$$
since $|h_s|\le b|\delta_s|/0.989$. The following bounds suffice.
$$
 (\delta_s)_+\le (1.011/a)[(h_r)_++|h_s-h_r|],
 \qquad E|h_s-h_r|\le w G/\log 2 .
$$
Using $E|\delta_s|=2E(\delta_s)_+$, these give $E|\delta_s|\le3.78(\delta_r)_++1.25G$, which is sufficient below.

## Gain when the evaluation point moves right

For $\delta_r\le0$, the terms already sum to at most $-(1-0.024)|\delta_r|-0.97G$. For $\delta_r>0$, we show $G\ge1.84\delta_r$. The case $r=0$ is then impossible by the mean constraint. For $s<r$,
$$
 \delta_r-\delta_s
 \le \log\frac{Q(c+s+h_r)}{Q(c+s+h_s)}
 \le\log(1+1.011(h_r-h_s)/a).
$$
Here $h_r>0$ and $\log Q$ is concave. For $0\le d\le w$,
$$
 \log(1+d/r)\ \ge\
 \frac{\log(1+w/r)}{\log(1+1.011w/a)}\log(1+1.011d/a).
$$
The ratio decreases with $d$, as the ratio of the two derivatives decreases. For $s>r$, comparison of the two positive increments gives
$$
 \delta_s\ge \kappa(r)\delta_r,\qquad
 \kappa(r)=\frac{0.989}{1.011}\frac{a+0.989r}{a+1.011w}.
$$
In fact $\delta_s\ge\log(1+0.989h_r/T_s)$ and $\delta_r\le\log(1+1.011h_r/T_r)$. Use concavity of $\log(1+x)$ and $T_r/T_s\ge(Q(c)+0.989r)/(Q(c)+1.011w)$.

Therefore $E[1_{s<r}(\delta_r-\delta_s)]\ge\kappa(r)\delta_r$ by the zero mean identity. Keeping only the left half of the integral relative to $r$ gives the claimed gain since
$$
 \kappa(r)\frac{\log(1+w/r)}{\log(1+1.011w/a)}
 \ge\kappa(w)\frac{\log2}{\log(1+1.011w/a)}>1.84 .
$$
The product in the numerator decreases with $r$, by differentiation and $\log(1+w/r)\le w/r$. The last bound uses $\kappa(w)>0.96$ and the log ratio greater than 1.92.

The entire mean increment is thus at most $(1.65+0.024(1+3.78))\delta_r-0.97G\le0$ for positive $\delta_r$ too. This proves the potential inequality at transported points. Continuity of the potential for a bounded density (or lower semicontinuity) extends it to the support. The result uses no connectedness of the retained set.
