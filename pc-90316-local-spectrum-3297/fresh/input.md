# Corner effects. Derivation assignment for the revision of Physics Commons PC-90316

Scientific input. The following normalization is transcribed from section 2 of the public [initial manuscript](https://github.com/DTitovAI/physics-commons-research/tree/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum). Only that normalization and the target statements are supplied here. This is a fresh derivation of specific lemmas, not a priority claim. Zhang and Cui already obtained a stronger gap in [the earlier discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721).

## 2. Normalization and the energy identity

On $L^2(\mathbb R)$ write $X=x$, $Y=-i\partial_x/2$, $a=X+iY$, $N=X^2+Y^2-1/2$. The Fourier kernel is $\pi^{-1/2}e^{-2ixy}$. Put $L=\sqrt{\pi n}$, $c=(1+i)L/2$, and $E=nW_c\rho W_c^*$. Write
$$
 E_{jl}=W_{(j+il)L}E W_{(j+il)L}^*,\qquad j,l\in\mathbb Z.
$$
The constraints amount to $E\ge0$ and
$$
 \sum_{j,l}E_{jl}=I. \tag{2}
$$
The sum is weak and positive. It implies $E\le I$, $\operatorname{Tr}E=n$. Rank is unchanged.

Here are details. The coherent diagonal $f(z)=\langle z|E|z\rangle$ has integral $\operatorname{Tr}E$ in measure $d^2z/\pi$ by coherent resolution (also for positive bounded $E$). Its Fourier integral against $e^{2i\,\mathrm{Im}(\lambda\bar z)}$ is $e^{-|\lambda|^2/2}\operatorname{Tr}(E W_\lambda)$ for trace-class $E$. Indeed the integral of coherent projectors against the character has the coherent diagonal of $e^{-|\lambda|^2/2}W_\lambda$ by Gaussian integration. Coherent diagonals determine bounded operators by their power series. The dual characters for a period square of side $L$ have $\lambda\in(\pi/L)(\mathbb Z+i\mathbb Z)$. Conjugation by $W_c$ changes only phases. Thus (2) gives precisely the required trace and zeros. Conversely the constraints make the periodization of $f$ equal to one almost everywhere by Fourier uniqueness. Each finite positive partial sum has continuous coherent diagonal at most one everywhere. For any radius $\sqrt R$ the angular average bounds its number-basis entry $d_{jj}$ by $e^R j!/R^j$. Monotone diagonal convergence and positivity of increments give convergence of all entries. The limiting coherent series multiplied by $e^{|z|^2}$ converges locally uniformly by the same bound and $|d_{ij}|^2\le d_{ii}d_{jj}$ with arbitrarily large $R$. Therefore it equals $e^{|z|^2}$ everywhere, giving identity entries. The finite partial sums are bounded by identity on finite number vectors and hence on the whole space. This proves (2).

For a positive effect $A$ and a positive possibly unbounded weight $w$, write $\operatorname{tr}(w A)=\|w^{1/2}A^{1/2}\|_{\rm HS}^2$ with the monotone spectral truncation interpretation. Define
$$
 b(z)=\sum_{j\le0}(jL-z)_++\sum_{j\ge1}(z-jL)_+,\qquad
 D(E)=\operatorname{tr}((b(X)+b(Y))E).
$$
Since $E/n$ has both marginals uniform modulo $L$ by the axial zeros, their mean squared distances to the nearest cell center are $L^2/12$ each. Subtracting that squared distance from $(z-L/2)^2$ gives $2L b(z)$ by telescoping at successive edges. Thus
$$
 \operatorname{Tr}(N\rho)=L^2/6-1/2+(2L/n)D(E). \tag{3}
$$


## Mathematical tasks

Let $F_{st}$ be four positive operators summing to identity with signs $s,t=\pm1$. Let
$J(F)=\sum_{st}\operatorname{tr}([(-s X)_++(-t Y)_+]F_{st})$, $C=\inf J$.
Assume as input from Appendix A that $C<\infty$ and $\limsup_n\inf_{(2)}D(E)\le C$ without a rank cap.
For $d(+)=0,d(-)=-1$, write $A_{st}^{(n)}=E_{d(s),d(t)}$.
Re-derive the following from the stated inputs, providing a rigorous proof or identifying any missing step. No other part of the original argument is an input.

3. For $n\to\infty$ and bounded $D(E)$, extract simultaneous weak operator limits, prove that they sum to identity and that $J(F)\le \liminf D(E)$ along the subsequence. Deduce the minimum comparison.
4. Adjacent limiting effects of any minimizer of $J$ (opposite on exactly one sign) cannot dominate a common nonzero positive rank-one operator.
5. Along a weakly converging subsequence with $D(E)\to C$, all four individual effects converge strongly.
6. For any four effects with finite $J$ prove that the essential spectrum of $F_{++}$ is $[0,1]$. A Fredholm index argument using a continuous phase as a position multiplier may be explored. Include any index calculation and all compactness and domain justifications. Verify also the consequence for the number of eigenvalues in each open interval inside $(0,1)$ when $D(E)\to C$.
