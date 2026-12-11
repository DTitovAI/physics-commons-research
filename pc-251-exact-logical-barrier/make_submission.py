"""Serialize the verified L=7 basis and complete sublevel components for Physics Commons."""
from collections import deque
import json
from pathlib import Path
import sys
from memory import Code, bits


def table(moves, labels, nchecks):
    hits = [[] for _ in range(nchecks)]
    for q, delta in enumerate(moves):
        for i in bits(delta):
            hits[i].append(q)
    queue = deque([0])
    seen = {0:0}
    while queue:
        s = queue.popleft()
        candidates = (range(len(moves)) if s.bit_count()<=1 else
                      {q for i in bits(s) for q in hits[i]})
        for q in candidates:
            v = s ^ moves[q]
            if v.bit_count()>4:
                continue
            value = seen[s]^labels[q]
            if v in seen:
                assert seen[v]==value
            else:
                seen[v]=value
                queue.append(v)
    assert len(seen)==36016
    return [[format(v,"x"),format(seen[v],"x")] for v in sorted(seen)]


def main(output):
    c = Code(7)
    # Our A/B ordering is right/left in the participant format; cell coordinates agree.
    def physical(word):
        return sum(1 << (2*(q%c.volume)+1-q//c.volume) for q in bits(word))
    x = [physical(v) for v in c.x_logicals]
    z = [physical(v) for v in c.z_logicals]
    xchecks = [physical(s) for s in c.x_stabilizers]
    # Mirroring the stabilizer also inverts its center. Return the center labels
    # to x+7y+49z order before encoding syndrome bits for the checker.
    zchecks = [0]*c.volume
    for i,stabilizer in enumerate(c.z_stabilizers):
        x0,y0,z0 = c.coordinates(i)
        zchecks[c.site(-x0,-y0,-z0)] = physical(stabilizer)
    deltas_x = [c.pair(1<<q,zchecks) for q in range(c.size)]
    deltas_z = [c.pair(1<<q,xchecks) for q in range(c.size)]
    assert all(v.bit_count()==3 for v in deltas_x+deltas_z)
    content = {"logical_x":[format(v,"x") for v in x],"logical_z":[format(v,"x") for v in z],
               "x_states":table(deltas_x,[c.pair(1<<q,z) for q in range(c.size)],c.volume),
               "z_states":table(deltas_z,[c.pair(1<<q,x) for q in range(c.size)],c.volume)}
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(content,separators=(",",":"))+"\n")
    assert output.stat().st_size<=16_000_000


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path("submission/certificate.json"))
