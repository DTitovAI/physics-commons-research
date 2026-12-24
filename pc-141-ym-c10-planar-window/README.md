# PC-141 · YM-C10

**Partial result for expert review.** For the $U(N)$ Wilson plaquette at $\beta=10$ in four dimensions, the proposed asymptotic mean enclosure is $[0.9685,0.9755]$. The width goes from $0.0095$ to $0.0070$ relative to [Huai-Ming Yu #4702](https://github.com/OpenRSI-Foundation/physics-commons/issues/4702). The result uses the initial spectral and trace estimates of that work.

Read [the claim and elimination](proof.md), [the 112-edge bound](upper.md), [the temporal and contour estimates](lower.md) and [the scope audit](audit.md). The [work log](log.md) records the development. The [selected reruns](trace.jsonl) contain UTC times, commands, hashes and output for four local checks. They constitute a partial technical record only.

From this directory with Python 3.9 or later and assertions enabled, run

~~~text
python3 -I -B stencil.py
python3 -I -B loops.py
python3 -I -B contract.py
python3 -I -B certificate.py
~~~

[Expected output](check_output.txt) and file digests in SHA256SUMS accompany the proof. No third-party packages or network access are required. These checks verify finite ingredients only. The argument about the rank and volume limits requires mathematical review.

Text and data under CC BY 4.0. Code under Apache-2.0.
