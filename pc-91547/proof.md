# Periodic trapping with one slow site or two opposite slow sites

Denis Titov (DTitovAI) · PC-91547 · partial result

## 1. Statement

A continuous-time nearest-neighbour walk on the line jumps fairly after an independent exponential hold of mean $m_i$ at site $i$. The positive means have period $n$ and mean one. Start the phase with probabilities $m_i/n$ and measure displacement on the full line. Write $G_k(t)$ for the expected squared distance $(|X_t|-k)_+^2$ outside the window. A superscript $0$ indicates the homogeneous walk.

**Theorem.** For all $t>0$ and integer $k\ge1$ we have $G_k(t)\ge G_k^0(t)$ in the following two classes, up to translation.

1. For any $n\ge2$, all means equal $a\in(0,1]$ except one with mean $a+n(1-a)$.
2. For $n=2m$, $m\ge2$, all means equal $a$ except at sites $0,m$, where they are $a(1+c+b)$ and $a(1+c-b)$, with $c\ge b\ge0$, $a=m/(m+c)$.

For thresholds through the first period in each class, we also prove a monotonicity statement. In the first class the statistic is nondecreasing in $1-a$. In the second it is nondecreasing in $b^2$ at fixed $c$. Thus the **least** value at fixed total excess holding time on the two opposite sites is attained at the equal split. The resulting shorter period has a single exceptional site. There is no smallness assumption on the contrast.

The starting [note by Zhang and Cui](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md) gives the clock and period reductions, all periods up to four and other regimes. The [weak-contrast analysis](https://github.com/gawakkyu0603-bit/physics/blob/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91547/proof.md) gives positive second variation and uniform results near the homogeneous sample. [Exterior comparisons](https://github.com/fykuang02/open-problem/blob/25ed2a897ff38d2f3c41867e75f9e52942c97c7b/problems/PC-91547/README.md) also apply in certain tail regimes. We address the all-time, all-threshold question for the two geometries above, including unbounded period and contrast. The unrestricted comparison remains open here.

## 2. Threshold transform and finite-cell formula

Write $D_0 f(i)=(f(i+1)+f(i-1))/2-f(i)$, $M=\operatorname{diag}(m_i)$, $R=(sM-D_0)^{-1}$ for $s>0$. Brackets with displacement subscript $j$ denote the average of entries $(i,i+j)$ over one period. As in the starting note, the Laplace transform of the displacement distribution is $[MRM]$. Multiplication gives $s^2MRM=sM+D_0+D_0RD_0$. The first two terms vanish against the test since it vanishes at $0,\pm1$. The second difference applied twice to $(j-k)_+^2$ gives $(\mathbf1_{j=k-1}-\mathbf1_{j=k+1})/4$. Averaging, adding the reflected test and using symmetry gives

$$
s^2\widehat G_k(s)=S_k=\tfrac12([R]_{k-1}-[R]_{k+1}).
\tag{1}
$$

The kernels decay geometrically for fixed $s>0$ by killing, so summation by parts on the line is legitimate.

Set $z_i=1+s m_i$. Define $X_j$ as the average over starting sites of half the trace of the length-$j$ transfer product, in order along the line, with factors
$$
P_i=\begin{pmatrix}2z_i&-1\\1&0\end{pmatrix}.
$$
In particular $X_0=1$. Put $A=X_n$, $D=\sqrt{A^2-1}$, $r=A-D$. Then

$$
 S_k=\frac{X_{n-k}-rX_k}{D}\quad(1\le k\le n),\qquad
 S_n=r,\qquad S_{k+n}=r S_k\quad(k\ge1).
\tag{2}
$$

Here is a derivation. The interval continuant is the determinant with diagonal $2z_i$ and neighbours $-1$, with empty and minus-one lengths valued $1,0$. Let $C_j$ be its start average at length $j$. Matrix multiplication gives $2X_j=C_j-C_{j-2}$ for $j\ge1$. In the cell with multiplier $e^{i\theta}$ across the seam, the doubled inverse problem has determinant $2(A-\cos\theta)$, by expanding along the seam or using the transfer recurrence. For a pair separated by $0\le j\le n$, unwrapping the final site, the real averaged inverse entry for the **undoubled** problem is
$$
 \frac{C_{n-j-1}+\cos\theta\,C_{j-1}}{A-\cos\theta}.
$$
Indeed an off-diagonal cofactor has two simple arcs from the first vertex to the second. Each contributes the determinant of the unused interval. The reversed arc has one extra phase, and the factor two in inverting the doubled matrix cancels that in the determinant. At $j=0,n$ use the diagonal minor and the appropriate phase. For $n=2$ the two arcs are parallel edges, equivalently the off-diagonal entries of the doubled matrix are $-(1+e^{\pm i\theta})$. Taking the half-difference in (1) thus gives the numerator $X_{n-k}-\cos\theta\,X_k$ for $k<n$. Integration over $\theta$ retains the unwrapped entry. The averages of $1,\cos\theta$ divided by $A-\cos\theta$ are $1/D,r/D$ by the geometric series.

For the remaining identities, the positive decaying Green function to the right of a source has period multiplier $r$ by the recurrence. Indeed, with zero value at a fictitious site one step to the left and initial value one, the recurrence with all $z_i>1$ grows strictly, and $A>1$ follows by positivity of the periodic determinant. The relation across a period includes the source as the leftmost site, by the recurrence at the following site. Consequently $[R]_{n\pm1}$ can be obtained by propagating to the right, using
$R_{i,i+n-1}=r(2+R_{i,i-1})$ from the source equation and $R_{i,i+n+1}=rR_{i,i+1}$. This proves (2), including the expression at $k=n$.

The multiplier $r$ is a Laplace transform of a probability law. Indeed $R_{i,i+n}/R_{i+n,i+n}$ is the first-passage transform by the Markov property, and the diagonal is periodic. We will prove complete monotonicity of contrast derivatives of $S_k/s^2$ for $k<n$. At $k=n$ this follows from $dr/dA=-r/D$ and the formulas for the contrast below. To pass the comparison with the homogeneous walk to all thresholds, use
$$
 \frac{S_{k+n}-S^0_{k+n}}{s^2}
 =r\frac{S_k-S_k^0}{s^2}+S_k^0\frac{r-r^0}{s^2}.
$$
Here $S_k^0=(1+s-\sqrt{s(s+2)})^k$ is itself a first-passage transform. This is the recursion in [Zhang and Cui, §4](https://github.com/DelicateNorman/periodic-trap-displacement/blob/644e8c06ca718f574ecd4f01c87ddaba2aa336cf/proof.md). We use the recursion for comparison to the homogeneous walk only.
    
## 3. Positivity tools

A function is CM if its derivatives of order $j$ have sign $(-1)^j$, allowing zero. We use products, positive linear combinations and rescaling of CM functions. A CM difference of Laplace transforms of continuous functions of at most polynomial growth gives a pointwise nonnegative difference of the originals. Indeed its signed derivatives at $(j+1)/t$, positively normalized, average that difference against gamma densities with mean $t$ and variance $t^2/(j+1)$. Take $j\to\infty$. Applying this after integrating the transform derivative over a compact parameter interval avoids differentiating the time-domain statistic. Growth here is at most linear by the stationary second moment. All the finite transform formulas are smooth for positive transform variable.

Use the rational class
$$
 \mathcal B=\left\{a_0+a_1 x+\sum_i b_i\frac{x}{x+d_i}:a_0,a_1,b_i\ge0,\ d_i>0\right\}.
$$
For positive $f$ in this class, $f^{-\nu}$ is CM for every $\nu>0$, and $x/f$ belongs to the class. In fact $f'$ is CM, and differentiating $f^{-\nu}$ iteratively proves the first property. The reciprocal $1/f$ is a constant plus a sum of nonnegative multiples of $1/(x+d)$, $d\ge0$. To see this, combine repeated poles and use $f'>0$ on each real branch in the nonconstant case. Its zeros interlace its poles with positive reciprocal residues, including a possible zero at zero. Counting the branches gives all zeros. Multiplication by $x$ proves the second property. Conversely, the reciprocal of a positive constant plus such a sum, or of the sum alone, lies in $\mathcal B$ by the same argument with negative residues. Constants and missing poles are handled by deletion. In particular a bounded member of $\mathcal B$ subtracted from its limit at infinity gives a CM function.

Use length-indexed polynomials
$$
 z=1+x=\cosh u,\quad C=\sinh u,\quad T_j=\cosh(ju),\quad
 U_j=\sinh(ju)/C .
$$
Thus $U_0=0,U_1=1$, and $U_j$ is the usual second-kind polynomial with index $j-1$. Primes hereafter refer to $x$. For $j\ge1$,
$$
 L_j=U_j'/U_j=\sum_{i=1}^{j-1}\frac1{x+1-\cos(i\pi/j)},\qquad
 Z_j=T_j/U_j=(z+C^2 L_j)/j.
\tag{3}
$$
Both $Z_j$ and $Z_j/(x+2)$ are in $\mathcal B$, by (3) and $C^2=x(x+2)$, using $d_i=1-\cos(i\pi/j)<2$. For $j\le n$, $L_n-L_j$ is CM by termwise pairing of rates. So is $U_j/U_n$ by pairing linear factors, and $1/U_n$ is CM. We use $T_j'=j U_j$.


## 4. One slow site

Let $d=1-a$, $x=as$, $g=d/a$, $h=ds=gx$. Each word of length $j\le n$ has at most one marked site. The trace is affine in the increment on that site. By cyclic symmetry the derivative at any one site of a constant word is $T_j'/j=U_j$. Its probability of inclusion is $j/n$ and the increment is $nh$. Therefore
$$
 X_j=T_j+h T_j',\qquad \partial_d X_j=-d s^2 T_j''.
$$
The derivative is at fixed $s$, including the change in $x$. Write $U=U_n$ and
$$
 Y=\frac{D^2}{C^2 U^2}=1+g+g(1+n^2g)\frac{x}{x+2}+2g x L_n.
\tag{4}
$$
This follows by squaring $A=T_n+nhU$ and using (3). In particular $Y\in\mathcal B$. At $k=n$ the derivative of $S_n/s^2$ is $d r n L_n/(C\sqrt Y)$, which is CM.

For $1\le k<n$ put $l=n-k$, $V=U_l$, $J=L_n-L_l$. By (2),
$$
 \frac{\partial_d S_k}{d s^2}
 =\frac{r T_k''}{D}+\frac{(A X_l-X_k)T_n''-D^2 T_l''}{D^3} .
\tag{5}
$$
Use the limit when $d=0$. The first term is CM since $T_k''=k U_k L_k$. The second is
$$
 \frac{V}{U\sqrt Y}\left(k L_l\frac{P}{CY}
                + n J\frac{H}{CY}\right),
 \qquad
 P=Y-n^2 g^2\frac{x}{x+2},\quad
 H=\frac{Y+1+g+e\,x/(x+2)}{2},\quad
 e=g(1+n(2l-n)g).
\tag{6}
$$
For the algebra, $A X_l-X_k=C^2 UV+h(l U T_l+n T_n V)+h^2 n l UV$, by the hyperbolic difference formulas. Substitute $T_j''=jU_j L_j$ and (3). Dividing the numerator of the second term in (5) by $C^2 U^2 V$ gives $kL_l P+nJ H$.

Define
$$
 W=\frac{x}{(x+2)Y},\qquad W_\infty=(1+ng)^{-2}.
$$
Then $W\in\mathcal B$: its reciprocal is
$(1+g)(1+2/x)+g(1+n^2g)+2g(x+2)L_n$,
a nonnegative constant plus nonnegative simple fractions. Since $n^2g^2 W_\infty<1$, $P/Y=1-n^2g^2 W$ is CM. The same argument applies to $H/Y$ for $e\le0$, using $-e\le n^2 g^2$.

When $e>0$, the factor $1/C$ in (6) matters. We claim that $(1+eW)/\sqrt{x}$ is CM. Indeed $W=\sum_i w_i x/(x+d_i)$ with $\sum_i w_i=W_\infty$, since $W(0)=0$. Inverting against $x^{-1/2}$ amounts, up to the constant $1/\sqrt{\pi}$, to
$$
 (1+eW_\infty)t^{-1/2}
       -e\sum_i w_i\int_0^t d_i e^{-d_i u}(t-u)^{-1/2}\,du.
$$
For each $d_i$ the integral is at most $2(1-e^{-d_i t})t^{-1/2}$ by the integral Chebyshev inequality for oppositely ordered functions. Since $eW_\infty\le1$, the result is nonnegative. Multiplying by $(x+2)^{-1/2}$ and adding the positive part $(1+g)/(CY)$, with the common factor $1/2$, proves that $H/(CY)$ is CM. This proves (5) has the desired sign after Laplace inversion. Integrating from $d=0$ and using §2 proves the first class.

## 5. Two opposite slow sites

Let $n=2m$, $x=as$, $p=c^2-b^2$, $U=U_m$, $Z=Z_m$ and set
$$
 B=T_m+cxU,\quad B_\pm=T_m+(c\pm b)xU,\quad
 Y=B_+B_-,\quad \Phi=Y/U^2,\quad
 \Psi_j=x+2+2cZ_j+px,\quad \Psi=\Psi_m .
$$
These are new definitions of $Y$ and $U$ for this section. The case $c=0$ is immediate. Expansion in the two marked sites gives
$$
 X_j=T_j+\frac{j}{m}cx U_j+2p x^2 U^2 w_j,\qquad
 w_j=\frac{(j-m)_+}{m}\frac{U_{(j-m)_+}}{U}.
\tag{7}
$$
Indeed the proportion of intervals containing both sites is $(j-m)_+/m$. In the circular trace of such an interval the two arcs have lengths $m,j-m$. Replacing the two changed factors by the matrix with upper left entry 2 and all others zero gives the mixed coefficient $2U_m U_{j-m}$. It follows that
$$
 A=2Y-1,\qquad Y-1=xU^2\Psi,\qquad
 U^2/D=\frac1{2\sqrt{x\Phi\Psi}}.
$$
In particular $U^2/D$ is CM since $\Phi=(Z+(c+b)x)(Z+(c-b)x)$ and both factors and $\Psi$ are in $\mathcal B$. Also $1/B_\pm=1/[U(Z+(c\pm b)x)]$ is CM. The ratio $Z/\Phi$ is CM, as $Z/(Z+h x)=1/(1+h x/Z)$ is CM for $h\ge0$. At $k=n$, $\partial_{b^2}(S_n/s^2)=2a^2 r U^2/D$.

For $1\le k<n$, $l=n-k$, we have
$$
 \frac{\partial_{b^2} S_k}{2a^2s^2}
    =\frac{U^2}{D}\left(r w_k+
       \frac{A X_l-X_k}{A^2-1}-w_l\right).
\tag{8}
$$
The $r w_k$ term times $U^2/D$ is CM. Put
$t_0=|m-k|$, $\mu=t_0/m$, $q=U_{m-t_0}/U$, $v=U_{t_0}/U$.
Both ratios are CM. Denote the last two terms inside the parentheses, together, by $E$.

**First half, $k\le m$.** The expression is
$$
 E=q\left(\frac B{A+1}+\frac{\mu c x U}{A-1}\right)
     +\frac{(1-\mu)v}{2}
          \left(\frac{x+2+cZ}{\Psi}+\frac{T_m B}{Y}\right).
\tag{9}
$$
For both (9) and the next case, the identities used in (7) are
$$
 X_{m-t_0}=v+qT_m+(1-\mu)cxUq,\qquad
 X_{m+t_0}=\mu v A+q B+\mu cxUq+(1-\mu)v(2T_m B-1).
$$
All factors in (9) are CM. In fact $B/Y$ is the mean of $1/B_\pm$ and $T_m/B_\pm=Z/(Z+(c\pm b)x)$. Also $cxU/(A-1)=c/(2U\Psi)$. Finally
$$
 \frac{x+2+c Z}{\Psi}=\frac12\left(1+\frac{2+(1-p)x}{\Psi}\right).
$$
For $p\le1$ the numerator of the fraction is $(1-p)(x+2)+2p$, and $\Psi/(x+2)$ is in $\mathcal B$. For $p>1$, $x/\Psi$ is a bounded member of $\mathcal B$ with limit at most $1/(1+p)$, so $1-(p-1)x/\Psi$ is CM.

**Second half, $m<k<2m$.** Now
$$
 E=q\left(\frac B{A+1}-\frac{\mu c x U}{A-1}\right)
      +(1-\mu)v\,\frac{cZ+p x}{\Psi(A+1)} .
\tag{10}
$$
For the last term use $0\le p/c\le c+b$, so the ratio $(Z+(p/c)x)/(Z+(c+b)x)$ is a nonnegative combination of $1$ and $Z/(Z+(c+b)x)$. The remaining factors are CM. In the first term separate the fraction $1-\mu$ of the positive summand. For the rest use
$$
 \frac B{Y}-\frac{cxU}{Y-1}
     =\frac{Z}{\Phi}\frac{\Psi_{2m}}{U\Psi_m},
 \qquad Z_{2m}=Z-\frac1{2U^2 Z}.
\tag{11}
$$
There is an available factor $x^{-1/2}$ from $U^2/D$ in (8). The following fact finishes the proof.

**Root comparison.** For $c>0$, $p\ge0$, $m\ge2$,
$$
 W_*(x)=\frac{\Psi_{2m}}{\sqrt x\,U_m\Psi_m}
$$
is CM. Put $H_j=U_j\Psi_j$. Its $j$ zeros are simple and negative. Write their positive rates as $\lambda_{j,1}<\cdots<\lambda_{j,j}$. They interlace the rates $d_{j,i}=1-\cos(i\pi/j)$ of $U_j$, starting with a zero of $H_j$. Indeed $\Psi_j$ has positive slope between its genuine poles by (3), with a zero in each interval including the exterior ones. The first zero lies between $-d_{j,1}$ and zero.

Moreover $\lambda_{m,1}\le4\lambda_{2m,1}$. Let $\lambda_{2m,1}=1-\cos\theta$ with $0<\theta<\pi/(2m)$. At $x=\cos\theta-1$, $Z_{2m}=\sin\theta\cot(2m\theta)$. Consequently
$$
 \Psi_m(\cos(2\theta)-1)
   =2-4\cos\theta-2(1+p)(1-\cos\theta)<0.
$$
This point lies before the first pole in the rate variable. Thus $\lambda_{m,1}\le1-\cos(2\theta)\le4\lambda_{2m,1}$.

Now $W_*=x^{-1/2}H_{2m}/(U_{2m}H_m)$. Its negative logarithmic derivative is the Laplace transform of
$$
 \frac12+\sum_{i=1}^{2m-1}e^{-d_{2m,i}t}
        +\sum_{i=1}^{m}e^{-\lambda_{m,i}t}
        -\sum_{i=1}^{2m}e^{-\lambda_{2m,i}t}.
$$
Pair $d_{2m,i}$ with $\lambda_{2m,i+1}$. The first-rate deficit is at most
$\max_{0\le y\le1}(y-y^4)=3/4^{4/3}<1/2$.
So $-(\log W_*)'$ is CM. Applying Leibniz's rule recursively to $-W_*'=W_*[-(\log W_*)']$ proves the assertion. This establishes (10) with its common factor, hence (8). Integrate from $b=0$, apply §4 to the period-$m$ sample, then use §2. This proves the theorem.

## 6. Why one stronger bridge comparison fails

One might try to compare the clock Jensen gaps in (1) before summing over jump counts. Even with a single marked site this fails. Use period three, eleven signs and Dirichlet$(1,\ldots,1)$ fractions on the twelve holding intervals. The fraction of time on the marked phase, given $j$ marked visits, has the Beta$(j,12-j)$ law, with point-mass conventions at the endpoints. Test its excess above $99/100$. The subtractive Jensen term is zero since the uniform phase mean is $1/3$. Summing over words and phases, the contribution at displacement three divided by that at displacement one is exactly
$$
 1571161532500/1279556937269>1.
$$
The [check](check.py) uses the order-statistic formula for the excess, $\mathbb E(j-L)_+/12$ for $L$ binomial with 12 trials and success probability $99/100$. This obstruction concerns a stronger coefficient comparison. The continuous-time theorem retains all jump counts.

For arbitrary profiles, mixed coefficients of the cyclic trace involve all the arc lengths between marked sites. Already with two sites at unequal spacings, (7) uses two different short arcs, and the double-angle comparison (11) no longer applies directly. No conclusion for all profiles is drawn from the finite checks.

