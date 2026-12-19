# How to verify the uniform constants

The [proof](proof.md) uses only the strict inequalities checked below. [bounds.py](bounds.py) uses python-flint 0.8.0, Arb real balls, 300-bit precision and exact integer combinatorics. The calls use the default arguments and assertions enabled. Operations on intervals enclose the image of the entire input box. An inconclusive test of a strict inequality fails the replay. The calculation is separate from the finite enumeration in [finite.py](finite.py).

## From the residue identity to tolerances

Write $q_j=(D_s^j q)(x)$ for $q=g$ or $a$ as in the proof. Let $M_0=2048$, $\delta=(1+u)/M_0\ge1/N$, and set
$$
 Z_q=\sum_{j=3}^6 |q_j|\delta^{j-3}+2\|D_s^7 q\|_0\delta^4.
$$
Then (1)–(2) in the proof bound the error in $\mathcal E_s q$ after the quadratic term by $Z_q/N^3$. Multiplication by $h+1=uN+1$ gives
$$
 m^2|e_g|\le (1+u)^2\big(|g_2|+(u+\delta)Z_g\big).
$$
For the terminal amplitude, check $a_0>1$ and form
$$
 R=(1+u)^2(|a_2|+\delta Z_a)/a_0,\quad T=(1+u)|a_1|/a_0+R/M_0 .
$$
Here $\mathcal E_1a/a_0=1+w$ with $|w|\le T/m$ and $|w-(1+u)a_1/(m a_0)|\le R/m^2$. The code checks $T/M_0<0.01$. Thus $\mathcal E_1 a>0.99$ and $m^2|e_a|\le R+T^2$ by the scalar log series.

## Enclosing the series

Use $M=112$ Maclaurin coefficients in $y$ of $F,k,a$ from [runs.md](runs.md). In particular the coefficient of $P(ry)$ is $2r^i/(i!(i+2))$. The Lambert value is enclosed by Arb. Analytic bounds at radius two give $|q_i^{\rm Mac}|\le C2^{-i}$ with $C=64,64,10^8$ respectively. For $0\le j\le16$ the omitted sum weighted by $\binom ij$ is at most
$$
 \operatorname{tail}(j,C)=3C\binom Mj 2^{-M}.
$$
Indeed the ratio $\frac12(i+1)/(i+1-j)$ is at most $3/5$ after the cutoff, even with a further linear weight $i+1$ (multiply by $(i+2)/(i+1)$). For the latter weight one may replace $C$ by $3MC$. These bounds also enclose the error in the normalized derivatives on $[0,1]$. The function jet translates a polynomial by the entire interval for $x$ and enlarges each resulting coefficient by the appropriate symmetric error ball.

## Absolute norms for the last remainder

For $q=\sum q_i^{\rm Mac}y^i$ use
$$
 \|q\|_j=\sum_{i\ge j}\binom ij |q_i^{\rm Mac}|.
$$
The product rule is bounded by convolution of norm lists. Differentiation gives $(j+1)\|q\|_{j+1}$. For $T_x q=(q(y)-q(x))/(y-x)$ one has
$$
 \|T_x q\|_j\le \min\{\|q\|_{j+1},\ \|q\|_j/(1-x)\},
$$
omitting the second option at one. Expand $T_x y^i=\sum_{\ell=0}^{i-1}x^\ell y^{i-1-\ell}$ and either sum binomial coefficients or use the geometric sum. For a series $w$ whose absolute constant is at least $c$ and whose nonconstant part has norm at most $d<c$, take
$$
 B_0=1/(c-d),\qquad B_j=B_0\sum_{i=1}^j\|w\|_i B_{j-i}.
$$
Then $\|1/w\|_j\le B_j$ by the geometric series and the differentiated product identity for $w(1/w)=1$. This certifies analyticity in a neighborhood of the closed disk in the applications here.

The program checks $\|k\|_0<0.211$ and uses this inverse rule for $1+s k$. Write $F_i$ for the Maclaurin coefficients of $F$ in this paragraph. Let $W=-V/(y-x)=-T_x V$. Its constant is at least $-F_s'(0)=1-s(1+F_1)$ because the contribution
$$
 -s\sum_{i\ge2}(1+(i-1)u) F_i x^{i-1}
$$
is nonnegative. The code checks $F_3<0$ and $-F_2>\sum_{i\ge4}(i+1)|F_i|$ using the tail bound with $(j,C)=(1,256)$ for the latter sum. Also $F_1=-2r/3$ lies between $-1$ and zero. The nonconstant part of $W$ has norm at most
$$
 s\sum_{i\ge2}(1+(i-1)u)|F_i|\sum_{\ell=0}^{i-2}x^\ell .
$$
Here tail$(2,1024)$ suffices since $i(i-1)=2\binom i2$. For its norms of positive order apply the divided-difference rule after removing the constant and linear terms of $V$. The input coefficients for $i\ge2$ are bounded by $s(1+(i-1)u)|F_i|$, with the extra linear weight allowance for the tail.

The routine normtest uses upper endpoints of $x,u$ and $s=1$ in all these majorants, and checks $c>d$ in each box. The coefficient of $y$ of $F_s$ has magnitude at most one. For $yF_s$ use tail constant 128. The identity
$$
 D_s q=-yF_s(T_x q/W)'
$$
now costs two orders of norms in each application. Starting at order 14 and applying this rule seven times bounds $\|D_s^7 q\|_0$. All comparisons use nonnegative upper bounds. In particular each of the two alternatives in the divided-difference bound is sufficient on its own.

## Local values and derivatives over the whole interval

Divide the real $x$ interval into 64 equal closed boxes and the $s$ interval into 32. Include a separate terminal pass with exactly $s=1$. There is no root sampling. At each point one has $u=F_s/(F_s-xF_s')$ and $\rho=F_s/(2F_s-xF_s')$ evaluated at $x$. The calculation checks $F'<0,F''<0$ and $\rho'(x)<0$. This covers every density. In majorants one may cap an upper bound for $u$ at one.

For local Taylor coefficients $f_i=F_s^{(i)}(x)/i!$, the coefficient at degree $j$ of $V/(y-x)$ about $x$ equals
$$
 (1+uj)f_{j+1}+u x(j+2)f_{j+2}.
$$
In the routine values, the constant of $V$ is dropped because it vanishes identically. Drop the constant of the current series for $q$, divide by this shifted series, differentiate, then multiply by $yF_s$. This gives $D_s q$ with $x,u$ held fixed. Starting with 14 terms of $q$ leaves at least two after six iterations. Only the constant is needed at the last step.

To differentiate the resulting local values as functions of the moving point $x$, the routine smooth uses a second Taylor variable. Each local Taylor coefficient $q_j$ of an input is lifted to the triple
$$
 (q_j,(j+1)q_{j+1},\binom{j+2}2 q_{j+2}).
$$
Now form $u,\rho$, the displayed quotient above, and the first two residue steps by truncated arithmetic with these triples. The lift accounts for dependence on $u(x)$ as well as on the evaluation point. If $w_i$ and $\rho_i$ denote the resulting outer coefficients through order two, the derivative to bound is
$$
 \frac{d^2w}{d\rho^2}=\frac{2(w_2-w_1\rho_2/\rho_1)}{\rho_1^2}.
$$
For $s=1$ the terminal pass uses the log of $a_0$ and the ratio for $c_a$. For the main curvature the code checks positivity and the reciprocal bound $1/f''<14/5$ directly from the derivatives of $F$. The loop in sums requires every enclosure to satisfy each corresponding strict limit in [proof.md](proof.md). The final two rational tests compare the uniform lower bound to $1/4$ and $1/4$ to the target via $\log(1+w)\le w$.
