# A finite-photon risk guarantee for adaptive binary spatial-mode sorting

Denis Titov, independent researcher. Written solution to the two risk inequalities for the Gaussian receiver in Physics Commons PC-1422.

### Result and receiver

Measure lengths in units of the intensity point-spread standard deviation \(\sigma\). Two equally bright, mutually incoherent sources lie at \(c\pm d/2\), with \(|c|\le1\) and \(1/50\le d\le2/25\). Condition on \(N=10^6\) independent incident photons. Each direct position has distribution \(c+G+(d/2)R\), where \(G\) is standard normal and \(R\) is an independent fair sign.

Use the first \(m=250000\) positions to find their sample mean. Center the Gaussian projector of a binary mode sorter at that mean plus a fixed but unknown offset \(|\delta|\le1/500\). Of the remaining \(n=750000\) incident photons, count those detected in the orthogonal complement. Write this count as \(K\), and let \(\eta\in[1/2,1]\) be the known common transmission of both modes. Use the single estimator

\[
                    T_\eta(K)=4\sqrt{\frac{K}{n\eta}}.
\]

It uses the incident second-stage budget in its denominator and assigns zero to \(K=0\). The centering data are used only for positioning the projector. At every allowed scene, transmission and offset, its mean squared error is **less than \(0.0000292\,\sigma^2\)**. For **every** measurable estimator based on \(N\) ideal direct-imaging positions, at \(c=0\) at least one of the two endpoint separations gives error **greater than \(0.000420\,\sigma^2\)**. This compares worst-case risks, including biased estimators. The two targets in the official specification are \(0.000040\,\sigma^2\) and \(0.000100\,\sigma^2\), respectively. The quantum reference \(Q=4\sigma^2/N\) is its local variance benchmark. The optical assumptions include a full image line, perfect Gaussian projections, independent mode-independent loss, and zero background.

### 1. Error from counting the photons

For \(K\sim\mathrm{Binomial}(n,p)\) with mean \(\mu=np\ge9\),
\[
 \mathbb E(\sqrt K-\sqrt\mu)^2\le16/25 .
\]
Indeed, with \(S=\sqrt K-\sqrt\mu\), the identity \(2\sqrt\mu\,S=K-\mu-S^2\) and \(S^2\le(K-\mu)^2/\mu\) give, by the triangle inequality in \(L^2\),
\[
 \|S\|_2\le \frac12\left(1+\sqrt{3/\mu+1/\mu^2}\right)\le4/5 .
\]
Here \(\mathbb E(K-\mu)^2=v_K=np(1-p)\le\mu\) and \(\mathbb E(K-\mu)^4=3v_K^2+v_K[1-6p(1-p)]\le3\mu^2+\mu\). The identities follow by expanding the sum of independent centered Bernoulli variables. The last square root is bounded by \(3/5\), since \(3/9+1/81=28/81<9/25\).

Let \(e=\bar X-c+\delta\), \(r=d/2\), and let \(q\) be the complement probability before loss. Conditional on \(e\),
\[
 q=1-e^{-(e^2+r^2)/4}\cosh(er/2),\qquad K\sim\mathrm{Binomial}(n,\eta q).
\]
The bound \(\cosh u\le\exp(u^2/2)\) follows by comparing the even power series. Since \(r^2\le2\), this gives \(q\ge1-\exp(-d^2/16)\). Also \(q\le(e^2+r^2)/4\) by applying \(1-\exp(-z)\le z\) to each source. With \(d_0=1/50,\ d_1=2/25\),
\[
 \mu=n\eta q\ \ge\ \frac{n}{2}\frac{d_0^2}{16}
          \left(1-\frac{d_0^2}{32}\right)>9 ,
\]
using \(1-e^{-z}\ge z-z^2/2\) at \(z=d_0^2/16\) and monotonicity. Put \(L=4\sqrt q\). The binomial estimate yields
\[
 \mathbb E[(T_\eta-L)^2\mid e]\le B=\frac{16}{n(1/2)}\frac{16}{25},
 \qquad -\sqrt B\le \mathbb E[T_\eta-L\mid e]\le0 .
\]
The sign follows from concavity of the square root. The lower bound follows by Cauchy–Schwarz.

### 2. Error from the centroid and combination of the two stages

The preceding bounds on \(q\) give
\[
 -h\le L-d\le\frac{2e^2}{d},\qquad h=d_1^3/32 .
\]
For the lower bound use \(4\sqrt{1-e^{-d^2/16}}\ge d\sqrt{1-d^2/32}\ge d(1-d^2/32)\). For the upper bound use \(L\le\sqrt{d^2+4e^2}\) and rationalize. Thus \((L-d)^2\le h^2+4e^4/d_0^2\). In expanding \((T_\eta-d)^2\) the conditional cross term is nonpositive whenever \(L\ge d\). If \(L<d\), it is at most \(2h\sqrt B\). This sign avoids an unnecessary loss in the finite-photon bound.

The centered first-stage position has variance \(V=1+r^2\) and fourth moment \(3V^2-2r^4\). Independence and symmetry of the \(m\) positions give
\[
 \mathbb E e^4 =
 \frac{3V^2}{m^2}-\frac{2r^4}{m^3}
       +\frac{6\delta^2 V}{m}+\delta^4
 \le M_4=\frac{3V_1^2}{m^2}+\frac{6D^2V_1}{m}+D^4 ,
 \qquad V_1=1+d_1^2/4,\quad D=1/500 .
\]
Consequently the dimensionless adaptive risk satisfies
\[
 R_{\rm sort}\le B+h^2+\frac{4M_4}{d_0^2}+2h\sqrt B
 < 0.0000292 < 10(4/N).
\]
For an all-rational check, \(h=1/62500\) and \(\sqrt B<523/100000\). The calculation includes randomness in both stages, every loss and the systematic offset. The bound is translation invariant, hence uniform over the required centroid field.

### 3. A lower bound for every direct-imaging estimator

Fix \(c=0\) and write \(\phi\) for the standard normal density. With \(r=d/2\) one position has density \(f_d(y)=\phi(y)e^{-r^2/2}\cosh(ry)\). Its score with respect to \(d\) is \([y\tanh(ry)-r]/2\). Its mean is zero, since \(\int f_d=1\); differentiation is justified on the compact \(d\)-interval by an integrable Gaussian envelope times a polynomial and \(e^{d_1|y|/2}\). Using \(|\tanh u|\le |u|\) and \(\mathbb E_d Y^4=3+6r^2+r^4\), its Fisher information satisfies
\[
 I(d)=\tfrac14\{\mathbb E_d[Y^2\tanh^2(rY)]-r^2\}
       \le \tfrac{d^2}{16}(2+6r^2+r^4).
\]
Let \(P_d\) be the full \(N\)-photon direct-imaging law. For product densities the sum of independent centered scores has variance \(NI(d)\). Integrate the pointwise derivative of the product density between \(d_0\) and \(d_1\), take its absolute value, then integrate in the observation. Tonelli's theorem and Cauchy–Schwarz now give
\[
 \|P_{d_1}-P_{d_0}\|_{\rm TV}
 \le \tfrac12\int_{d_0}^{d_1}\sqrt{NI(d)}\,{\rm d}d
 \le \frac{\sqrt N}{16}(d_1^2-d_0^2)
       \sqrt{2+6(d_1/2)^2+(d_1/2)^4}
 < 0.5325 .
\]
The final square root is less than \(71/50\). These differentiations involve densities alone and place no regularity condition on the estimator.

For any reported value \(z\), \((z-d_0)^2+(z-d_1)^2\ge(d_1-d_0)^2/2\). Multiply by the smaller of the two full-data densities, integrate, and use \(\int\min(p_0,p_1)=1-\|P_{d_1}-P_{d_0}\|_{\rm TV}\). For any measurable estimator \(A\), including one with infinite risk, this proves
\[
 \max\{R_A(0,d_0),R_A(0,d_1)\}
 \ge\tfrac14(d_1-d_0)^2(1-\|P_{d_1}-P_{d_0}\|_{\rm TV})
 >0.000420 >25(4/N).
\]
The worst-case direct-imaging lower bound exceeds the uniform sorter upper bound by a factor exceeding fourteen. This is a statement about squared errors within the specified model.

### Prior work, scope and reproduction

Tsang, Nair and Lu derived the separation quantum-information benchmark and studied spatial-mode measurements. Tsang also gave minimax comparisons valid for biased estimators. Grace, Dutton, Ashok and Guha introduced the adaptive strategy of estimating the centroid before binary mode sorting and analyzed its finite-photon performance by simulation. The contribution here is a pair of analytic worst-case inequalities for the specified finite experiment and an estimator that works throughout its prescribed loss and offset ranges. Experimental validation under all the stated conditions is a separate question. [Tsang, Nair and Lu](https://doi.org/10.1103/PhysRevX.6.031033), [Tsang on minimax resolution](https://arxiv.org/abs/1605.03799), [Grace et al.](https://doi.org/10.1364/JOSAA.392116), [PC-1422, OpenRSI Foundation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1422).

Run **python3 verify.py** for a rational replay of the bounds and independent small-sample checks of both fourth-moment identities. The accompanying Lean file verifies deterministic inequalities used in the estimates. The probability integrals and the full benchmark theorem are proved in this note. The note claims a written solution to the specified mathematical model and requests mathematical review.
