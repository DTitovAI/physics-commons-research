# Global cycles and both Hopf bifurcations of a calibrated cornstarch contact law

## What is being predicted

Richards, Royer, Liebchen, Guy and Poon observed oscillations and gave a time-and-strain contact relaxation law. Their Fig. 2 and Eq. (9) already explain how instrument inertia can destabilize steady flow, and they use a phase-plane argument for the strain-only law. The present calculation modifies the time-relaxation term in the homogeneous model at one mass fraction and one geometry. It gives a calibration-only predictor, a barrier at the singular jamming boundary, and the two nonlinear bifurcations for the frozen law. [Richards et al., 2019](https://arxiv.org/abs/1902.07655) · [Original experimental archive](https://datashare.ed.ac.uk/handle/10283/3357)

Write $g$ for shear rate, $f$ for contact fraction, $S$ for imposed stress, $J=76/89$, $D=.089$, $\phi=.470$, $K=.2625$, $\gamma=3213/32000$, $a=.425$, $m=5.1$ and $b=.94$. Define $\delta=J-f$, $j=\phi+D\delta$, $E(\delta)=.006(j/D)^2$ and $\eta(f)=E(\delta)/\delta^2$. Set $H(s)=\exp[-(m/s)^b]$ for $s>0$ and $H(0)=0$. The autonomous equations on $g\ge0,\ 0\le f<J$ are

$$K\dot g=S-\eta(f)g,\qquad \dot f=R(g,f)[H(\eta(f)g)-f],\qquad R=(g+a q(f/J))/\gamma.$$

The frozen cubic is $q(p)=(1-p)^3+1.05p(1-p)^2+p^3$. For $0<S<H^{-1}(J)=36.33676666518\ldots$ Pa there is exactly one equilibrium, at $f_*=H(S),\ g_*=S/\eta(f_*)$.

## A barrier at the singular viscosity

For any smooth strictly positive $q$ on $[0,1]$, every trajectory with finite initial $g$ in this flowing domain exists for all future time and stays a positive distance from $f=J$. The distance may depend on the initial state and the imposed load.

The coordinate axes point into the domain. Monotonicity of viscosity gives $0\le g(t)\le G=\max(g(0),S/\eta(0))$. Consequently $|\dot f|\le C=(G+a\max q)/\gamma$. Taking $w=g/\delta^2$ gives

$$K\delta^2\dot w=S-[E(\delta)-2K\delta\dot f]w.$$

Choose $S<L<H^{-1}(J)$ and a constant $E_*$ slightly below $E(0)$ with $SE(0)/E_*<L$. For sufficiently small $\delta_0>0$, chosen at most the initial gap, $E(\delta)-2KC\delta\ge E_*$ and $\sup_{[0,\delta_0]} E(\delta)S/E_*<L$. During any excursion into $0<\delta<\delta_0$ that starts at time $t_0$ with gap $\delta_0$, scalar comparison gives

$$w(t)\le S/E_*+(G/\delta_0^2)\exp[-(E_*/K)\int_{t_0}^t ds/\delta(s)^2].$$

Since $(1/\delta)'=\dot f/\delta^2\le C/\delta^2$, the integral is at least $(1/\delta(t)-1/\delta_0)/C$. Uniformly for sufficiently small positive gaps the actual sample stress $E(\delta)w$ is therefore below $L$. At such gaps $f>H(L)$, hence $\dot f<0$. A first downward crossing of this gap is impossible. The resulting compact bound gives global continuation for the ODE.

If the equilibrium is a hyperbolic source, it cannot be in the omega-limit set of a different trajectory: a small strictly outward-pointing Lyapunov ellipse for the source cannot be entered from outside, and any nonstationary initial state in a small enough ellipse eventually leaves. A compact omega-limit set cannot contain an axis point, since its full backward orbit must stay in the domain, whereas $\dot g>0$ at $g=0$ and $\dot f>0$ at $f=0,g>0$. Poincaré–Bendixson then implies that each non-equilibrium trajectory has a periodic orbit as its omega-limit set. This argument gives existence for every load in the open instability interval below. It does not require cycle uniqueness.

## The entire flowing equilibrium branch

The determinant of the Jacobian is $R\eta/K>0$. Parameterize the branch by $f\in(0,J)$ so $S=m(-\log f)^{-1/b}$. Multiplication by a positive factor removes the singularity in the trace:

$$\gamma\delta^2\operatorname{tr}= -\gamma E/K+
 (S\delta^2/E+a q)\delta [2b(-\log f)f\phi/j-\delta].$$

For $f\in(0,.01]$ the square bracket is negative by monotonicity of $-f\log f$ there. On $[.01,J]$ the interval program proves the scaled trace negative on $[.01,.27]$, positive on $[.28,.72]$, negative on $[.74,J]$, and strictly increasing and decreasing on the respective gaps. It verifies opposite signs at two decimal rational endpoints around each zero. The load is strictly increasing with $f$, so there are exactly two simple stability changes:

| transition | imposed stress (Pa) | angular frequency at onset (rad/s) | first Lyapunov coefficient in the normalization below |
|---|---:|---:|---:|
| lower | 3.873692425793460 | 12.3259400823 | −0.4120740742 |
| upper | 17.41751619850456 | 27.9110175725 | −0.1396949978 |

The equilibrium is a source between these loads and a sink on either open exterior interval below $H^{-1}(J)$. Both Hopf bifurcations are supercritical with respect to the real part of the eigenvalues. Near each endpoint the small attracting cycle lies on the interior, unstable-equilibrium side. The proof does not exclude coexisting large cycles outside this interval or determine absolute oscillation amplitudes of the material.

For the coefficient, let $A=-\eta/K$, $B=-g\eta'/K$, $\omega=\sqrt{\det}$ at a trace zero. The linear change $x=g-g_*$, $y=-(Ax+B(f-f_*))/\omega$ makes the linear part $( -\omega y,\omega x)$. If the two nonlinear terms are $P,Q$, the expression used is

$$8\omega l_1=P_{xxx}+P_{xyy}+Q_{xxy}+Q_{yyy}
 +[P_{xy}(P_{xx}+P_{yy})-Q_{xy}(Q_{xx}+Q_{yy})-P_{xx}Q_{xx}+P_{yy}Q_{yy}]/\omega.$$

Four directional order-three Taylor jets recover each required derivative by polarization. Both calculations evaluate on intervals enclosing the respective root and include every rounding error. The normalization of $l_1$ depends on the coordinates; its sign governs local criticality. [Kuznetsov, planar Hopf formula](https://www.scholarpedia.org/article/Hopf_bifurcation)

## Calibration and limits of the empirical claim

A separate program simulated 254 candidates/time-step combinations using only the lower-stress trajectory. The primary selection objective combined mean absolute distributional stress error and frequency error according to the formula in the code. The lower-load ranking selects (350,0). The authors report freezing these weights before the first higher-load evaluation. The pinned commit binds the weights, code and ranking. Its ancestry and the run log document the reported sequence. The time of the first private assessment has no independent timestamp. The same frozen material and instrument parameters apply at both loads. [Pinned calibration commitment](https://github.com/DTitovAI/physics-commons-research/blob/29171abe1328b27479c4c165f1863dc6a5bf38c0/pc-534/calibration-commitment.json)

On the archived higher-load trace, the constant-relaxation reference loss is 4.190535 Pa. The fitted weights give 4.051149 Pa in the same replay. [Reproduction files and SHA-256 digests](reproduction.md) Individual 32 and 16 microsecond results are 4.049543 and 4.051149 Pa. Their corresponding frequency errors are 0.007973 and 0.008750 Hz. The maximum calibration stress loss is 1.082073 Pa. The two available constant-load traces test one homogeneous material and geometry. Predictions throughout the stability diagram above are mathematical properties of the continuous ODE. Experimental validation of the entire interval, spatial bands, migration and tensorial transfer to other geometries remains open.
