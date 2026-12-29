# Technical work log

Reused the moment reduction of #11012 and examined the open case in #12620. A numerical search using the complementary rank-two projection at 19 instruments and products of individual rotation and circle modes gave no strict separating inequality on the tested grid. That attempt has no role in the certificate.

The first fourfold calculation used the polar annihilator and a projection cap. It closed 73822 boxes. Then the cap was dropped. For unrestricted azimuths the missing condition was a common fourth power. The order-one and order-two equations imply it via the two restricted rank sums. Replaying `python3 -IB check.py` with those tests and without the cap closed 230501 boxes. A second split order and algebraic expansion gave 174572. Ran `python3 -IB stress.py` for the additional controls. Details and boundaries are in [tests](tests.md) and [review](review.md).

The [technical record](trace.jsonl) includes dated notes, public retrieval metadata, proof drafts and tool records with verification inputs and outputs, all in UTC. It is selective. Some searches, experiments, edits, tool calls and outputs are omitted. Personal details have been removed where needed. There is no claim of a complete discovery transcript. See [tests](tests.md) for the reproducible checks.
