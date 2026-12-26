# Internal check of PC-14353

**Target.** Every table in the question, every pair of distinct parameters in the stated open interval, and the entropy maximizer versus the smooth measure. No sparse recurrence assumption. [Demers, ICM 2022, §5(1)](https://faculty.fairfield.edu/mdemers/research/2022.02.22.Demers_ICM.pdf) poses the rigidity issue. [Climenhaga, Demers, Lima and Zhang, Theorem 1.2](https://arxiv.org/abs/2308.08042) constructs particular tables with very different periodic exponents. Our test uses the smooth probability on each table.

**Possible failure from a singular transfer.** It is invalid to claim a measurable transfer has bounded values near a singular curve. For example, the absolute logarithm of distance to a smooth arc can have an arbitrarily large conditional median there even if globally integrable. The proof needs essential oscillation on almost every *whole* stable piece and the transverse intersection estimate. Applying (4) to a band parallel to those pieces would fail. Likewise merely knowing that almost every leaf has positive length does not control the inverse-length integral. We located the integral in the proof of Lemma 4.15 in the thermodynamic formalism paper and in the proof of Lemma 4.4 in the maximal entropy paper. The measure being disintegrated there is the smooth one.

**Independent sign and width check.** With the matrix entries $a,b,c,d$ in row order in (5), take a target stable vector of slope $-z<0$. Its preimage has slope $s=-(c+za)/(d+zb)$ and the forward arclength calculation starts with
$$
 a+bs=\frac{\det DT}{d+zb}=-\frac{u}{v+\tau(\kappa'+z)} .
$$
This recovers the order $u$ without using the wedge identity. The fixed-target derivative is also the Schur complement $(ad-bc)/a$. Interchanging the input and target cosines would invert the area estimate and give a first-order or larger strip error. In the disk test the exact angular tangent at a fixed target is quadratic in the source grazing cosine. The two tangent orientations are checked separately.

**Reversal and null sets.** The map $I$ acts on the post-collision section. The correct argument of the stable Jacobian for the reversed step is $ITx$, whose next point is $Ix$. No equality is evaluated at a tangency. All identities may be restricted to the common invariant regular set. The two image events can be strongly dependent. A union bound is enough.

**Endpoint.** A hypothetical equality at 0 and 1 gives the affine segment directly. No differentiation or pressure continuity at zero is used. The second derivative claim is only at 1.

**Scope of verification.** The source inputs are cited results. The script checks identities for rational examples including arbitrarily selected small cosines, without testing the source theorems. The universal argument is analytic. The targeted search found no prior matching submission or general proof. This is an internal review, with priority and validity subject to external checking.
