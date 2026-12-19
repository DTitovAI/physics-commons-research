# Selected development log, 2026-12-19 UTC

The accompanying trace.jsonl includes selected dated file versions, technical observations, verification commands and outputs. Personal data, machine-specific paths, the gated package, and some exploratory commands, intermediate edits and outputs are excluded. Earlier code versions in the selection are superseded by the pinned files.

- 21:42–21:43. Generate the icosahedral flag system and the 72-point cap candidate, cosine near 0.90748616933. Search from perturbations and independent starts. Try a tangent linear program and a separate two-orbit search for 150 points. The opposite-parity numerical value near 0.95565609 suggested a third-mirror contact.
- 21:43–21:47. With seeds.py, 72 points and seed 6243, the first fresh random start produced 0.9068492854571484. For 110 points, 340 starts produced 0.939117520755968, below the desired quality. A preliminary run with both sizes showed one match. The final witness retains only 72.
- 21:47–21:48. The 72-point configuration showed 147 contacts, tangent rank 141 and six rotational symmetries. Convert to signed permutations and use Newton steps with decimal residuals on 37 variables. In local.py the trial sufficient radius 1/10000 failed. The integer dual inequalities passed at 1/20000.
- 21:53–21:55. For two 60-point orbits, try the two extreme E-cap poles and use chord comparisons to settle the equality boxes. The integer enclosure in ico.py ruled out all better pairs. The three brackets have width 1e-16.
- 21:59. An extra corner test initially included negative antipodal dots in a squared comparison. Correct it to compare only positive dots and require positive attainment. Run corners.py, local.py and ico.py. The local official check on 72 alone confirmed a match at L0 overall. A deliberately coincident pair scored zero.
- 22:00–22:03. Freeze the mathematical files before checking listing and issue metadata. For a control, remove rotational rows from the diagnostic matrix. Its rank drops by three. Shift the three bracket intervals up one unit of 1e-16. All three fail the required signs.

The earlier numerical searches are discovery tools. Neither local nor symmetric optimality is inferred from lack of better random starts.
