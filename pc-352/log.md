# Work log for PC-352

10 December 2026, UTC. Consulted the public card, participant statement, and the earlier submission #117 on PC-324. Checked the role of the conventional forward-scattering basis in Turner et al. and the subspace variance in Bull et al.

Built the graph of allowed flips from periodic bitstrings. The two-site translation and reflection orbits reduce 103682 configurations to 4645 integer amplitudes. The original forward recursion reproduced the baseline Q of 111576891556. Optimized shell vectors with a normalized L-BFGS step followed by a positivity and fidelity projection and descent. Unconstrained amplitudes alone need not meet every fidelity condition. Converted the projected amplitudes to positive integers with separate shell scales.

The submitted trial gave Q = 55490949576 and a minimum squared overlap of 0.9900000049999932. The official local checker and the rational orbit calculation agreed on all 49 individual squared hops and losses as well as the total. A repeat of the variational search used a fresh destination. The optional dual search recovered every integer pair used by the exact certificate.

A first shell argument gives the positive bound 24/213125 at length 24. Its general-length form decreases toward zero. A substantially sharper certificate uses the four fixed singleton rungs, the 21 other rungs' overlap constraints and rational positivity tests of order five. The certified lower bound is greater than 0.05003513. A separate certificate would be needed to claim the exact optimum. The thermodynamic revival question remains open.

The checker and reference were supplied by the participant package at revision 915e1d190a1902739601a79d43a715ecf02ad283. The replay records the input hashes, commands, times and outputs. [Commands](README.md) · [Verification runs](trace/verification.jsonl) · [Public tool events](trace/tools.jsonl)
