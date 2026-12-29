# PC-91257 · Evidence for the construction and the exponent

This supplement to [issue #12164](https://github.com/OpenRSI-Foundation/physics-commons/issues/12164) adds 24 Codex tool calls and their results. The [proof](../proof.md) and [earlier technical log](../trace.jsonl) are unchanged from [the submitted version](https://github.com/DTitovAI/physics-commons-research/tree/4a34fd268614d7506eb9e67a95c0280df8c4b454/pc-91257).

**Limit of the record.** Two saved calls document the construction before the first proof write. I found no separate earlier tool event deriving $7/9$. It first appears in the title of the first write, which already contains the two scale estimates in §3. The time of a write does not establish when an idea first arose.

## Reading the [events](session.jsonl)

All times below are UTC on 28 December 2026. Numbers are the last two digits of each call ID. Event lines $2k-1$ and $2k$ contain call $k$ and its result.

* 01–05 and 07 retain source lookups for [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/11253) and [Sun](https://github.com/OpenRSI-Foundation/physics-commons/issues/12127).
* **06, 15:36:34.994**. The original project note in Russian proposes extracting an energy factor from derivative jumps of squared solutions to compensate a core change. It singles out the sixth derivative, stability on a fine mesh, positivity and exact eigenvalue control for testing.
* **08, 15:38:06.212**. A second note identifies the two coefficient polynomials in the Coulomb energy shifts and the fifth and sixth derivatives at a shell. Quantitative control of the exact nonlinear constraints remains unresolved at this stage. This note also appears at the start of the earlier log.
* **09, 15:38:39.548**. The first write gives §§1–3. Call 10 records the second use of the coefficient estimate. Calls 11–12 treat observation, jumps and admissible directions. Call 13 writes §7, including the exact compensation and the transport lower bound.
* 14–18 give tests and rereads. Call 19 corrects the density near the origin. Calls 20–21 check interpolation and the factor of three in the second moment on a nonzero control. Calls 22–24 record the internal review and source checks. Use the final proof for the corrected statements.

## Why the exponent is $7/9$

This paragraph is a retrospective reading guide written on 29 December 2026. It is separate from the timestamped events.

In §3 the bound on $|a_n\delta_n|$ has base $CN/n^3$ raised to $2n$. The tail becomes exponentially small above a constant multiple of $M=N^{1/3}$. Applying the coefficient estimate again, this time to the truncated $P_1$, gives a bound on $|a_n\delta_n^2|$ with base $C_2 M/n^3$. This gives the lower cutoff $m=\lceil D N^{1/9}\rceil$.

The two bounds for the core have bases proportional to $Mnb$ below the split and $Nb/n$ above it. At $n$ of order $M$ both scale as $N^{2/3}b$. Taking $b=\eta N^{-2/3}$ with small fixed $\eta$ controls both. In §7 the $m+2$ core sites give a transport lower bound $b/(40(m+2))$ before compensation. The correction is negligible at that scale, leaving the exponent $2/3+1/9=7/9$.

## Reproduction and scope

Run **python3 -IB trace/verify.py** from the pc-91257 directory. The [verifier](verify.py) reads the recorded commands as text. It joins the three proof fragments from calls 09, 11 and 13, then applies the literal replacements in 19 and 21. At each stage it checks the text against the snapshots on lines 2, 3, 4, 6 and 24 of the earlier log. The last version must also match proof.md byte for byte. This checks consistency of the records. It cannot establish completeness, authenticate timestamps independently or certify the theorem.

The [manifest](manifest.json) marks this as a partial technical extract. Personal data and original identifiers have been removed. Only selected tool events are included. Some compound calls and long or third-party outputs have been shortened, including outputs kept only as completion headers. The text of each retained output block is copied with line breaks between blocks. The standard time field uses whole seconds and source_utc preserves the original precision. The source checksum covers the paired redacted records reconstructed by the verifier. The second checksum covers session.jsonl.
