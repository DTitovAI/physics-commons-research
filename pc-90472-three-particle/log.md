# Technical log · PC-90472

20 December 2026 UTC. OpenAI Codex assisted with research, writing and tests. [Sources and scope](review.md).

The literature search covered Yang's finite odd cut, exterior products of three-forms and Reuvers' de Finetti estimate. The checked references are in the review. Random complex exterior matrices tested the CAR signs. The first Lean run required a noncomputable annotation for real division. The corrected scalar file passed.

## Selected development notes in order of recording

2026-12-20T10:05:32Z · For the 3-cut, use the k=1 exception in Reuvers 2612.22877v1, Remark II.2, giving operator error 2 (unnormalized). CAR gives H_X={A_X,A_X^*}=I-dGamma(rho1 X)+sum_i B(i_i X)^* B(i_i X). Hence any near-extremizer has a=max rho1 X close to 1 at large effective filling r=n(1-n/m). Write X=sqrt(a)e wedge g+sqrt(delta) h in a natural basis. Orthogonality g perp i_j h permits a joint rather than separate de Finetti estimate. Bounding the cross term merely by O(sqrt(delta*r)) is not enough. At a maximizing triple rho(Psi)=rho(X)+rho(Y) by filtering a single orbital, so the component without e in Psi has norm at most sqrt(delta). The cross term in H_X contains a commutator of pair and triple operators of norm O(sqrt r), and flips occupancy, saving another sqrt(delta). Compare to a loss of order delta*r. Need sharp odd pair bound and explicit finite cutoff.

2026-12-20T10:06:03Z · Avoid the commutator bound altogether. Let a in (0,1) be the top occupation of the optimizing triple form X, and let U be the occupied coefficient of Psi and V the unoccupied part of Y, on the other orbitals. Exact singular equations and the e-weight identity imply lambda=||L_h V||^2+||A_h U||^2, while ||L_g V||^2>=a lambda/||U||^2 and ||A_g U||^2>=a lambda/||V||^2. Combined with simultaneous pair bounds these exclude a genuinely mixed X at large effective filling. Test the stronger use of the full annihilator/creator complementary sectors for the same h.

2026-12-20T10:07:23Z · Reuvers Lemma III.3(i),(ii),(iv) allows retaining the actual quadratic fluctuations at a peak Gaussian instead of operator error 2. A pair cost is at most (1+sqrt(2))/2. For H_h diagonalize the Gaussian density P. For contraction i let b_i,c_i be pair annihilation/creation fluctuation lengths. Charge b_i c_i to (t_i b_i^2+s_i c_i^2)/2, t_i=(9-8p_i)/3, s_i=(1+8p_i)/3. Adding 1-sum p+sum pq on each triple gives 3/2 at Boolean vertices and is multi-affine. The complement orbital space has odd dimension, so parity forces a filled mode for odd particle count and an empty one for even count. With p=n-1,q=m-n+1, R=pq/(p+q-1), the two amplitude caps on U and complementary V are R-p/(p+q-1), R-q/(p+q-1). Test cutoff R>=3+sqrt(2). Also extract uniform upper min of R+C and a pure constant bound for mixed extremizers.

2026-12-20T10:08:10Z · Use H_X on Y, not Psi, for the first estimate. The odd sector 2p-1 in dimension 2p+2q forces at least one empty and one filled Gaussian natural orbital, hence amplitude squared <= R-q/(p+q-1). With x=a/(1+a), the mixed case gives lambda(3x-4x^2)+x <= 3/2+(1+sqrt(2))/2. If lambda>=3, then x>=1/3. The minimum on [1/3,1/2] is attained at the right endpoint. Therefore lambda<=3+sqrt(2) in the mixed case. Include a direct proof of the pair estimate by blocking singletons and splitting off one pair. The one-hole-pair case is dual to an ordinary pair bound.

## Checks

- Run `python3 -B check.py` in this directory. [Output](checks.txt).
- Run `lake env lean Auxiliary.lean` with Lean 4.35.0 and Mathlib. [Report](lean-report.txt).

The [technical record](trace.jsonl) contains selected timestamped notes, source metadata, technical file versions and verification commands with outputs. Earlier file fragments are superseded by the final version. Some searches, preliminary attempts, intermediate edits and command outputs are omitted. Earlier work is summarized separately. No external mathematical review is claimed.
