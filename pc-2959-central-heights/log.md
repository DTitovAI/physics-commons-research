# Development record

The linked [UTC technical selection](trace.jsonl) contains search inputs and selected article identifiers, dated technical notes, proof and implementation versions and checks. Search entries use the invocation time. A saved note uses its recording time. Private paths in diagnostic excerpts are redacted. The selection covers the development of this submission. It is a subset of the tool activity.

## Steps on 16 December 2026 UTC

* Read the [public card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2959) and checked GitHub and the two public catalogues. Located [`11.1.1](https://arxiv.org/pdf/2010.03177) and compared [finite tori](https://arxiv.org/abs/2009.08315) and [middle-layer repulsion](https://arxiv.org/abs/2609.07578).
* A reflection comparison of two independent copies suggested ordering between slabs. An endpoint trial on forward rays and an entropy argument made it work with just one endpoint moving. Comparing to the neighbouring even intervals reduces both tails to one positive event.
* I adapted the [odd cutset method](https://arxiv.org/pdf/1106.3594). A direct erasure in the shifted height field could break adjacency. A local density estimate on crossing edges gives a short list of possible exception sites. Only the decoder masks them. Including the same location list in a chain description removes the cost of specifying anchors in a large volume.
* For periodic mixtures I tested whether successive boundary limits could conceal coexisting infinite clusters. Truncating an infinite interface by its even side and retaining an information collar gives a count uniform in the incoming boundary. A separate outside-in exploration handles the case without an infinite positive component.
* Ran `python3 -B check.py`. An initial geometry never allowed the intended height 3. I changed that geometry to the four neighbours of a common site and retained a second geometry with multiple holes. Repeated the checks after the edit. Ran `lean Shift.lean`, made explicit the inverse arithmetic, then repeated the compiler check. See [checks](checks.txt) and [Lean report](lean-report.txt). Neither checks the full infinite-volume argument.

The scope of the quantitative bound and the remaining review questions are in [README.md](README.md). No external confirmation of this proof is claimed.
