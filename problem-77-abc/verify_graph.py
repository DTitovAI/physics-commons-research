"""Audit the return graph using integer shifts and exact rational arithmetic.
Run the upstream interval checker separately on the very same JSON.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import json, sys, hashlib

U = 1 << 52
DEFAULT = Path(__file__).resolve().parent / "submission" / "transport.json"
WORDS = list(product((-1, 1), repeat=5))

def require(test, reason):
    if not test:
        raise ValueError(reason)

def decimal(x, up=False):
    a = x * 10**9
    n = -(-a.numerator // a.denominator) if up else a.numerator // a.denominator
    return f"{n // 10**9}.{n % 10**9:09d}"

def analyze(data):
    C = data["rectangles"]
    L = data["links"]
    require(data["kind"] == "shift" and len(data["section"]) == 2, "section")
    require(data["symbols"] == [0,31] and data["iterate"] == 32, "coarse shift")
    require(len(C) >= 32 and len(data["paths"]) == 4, "graph size")
    adjacency = [[] for _ in C]
    for i,c in enumerate(C):
        expect = (1+WORDS[i][2])//2 if i < 32 else None
        require(c["patch"] == expect, "patch label")
    for j,l in enumerate(L):
        require(not l["hits"] and l["orientation"] in (-1,1), "no other hits")
        require(0 < l["return"][0] < l["return"][1], "times")
        require(0 <= l["from"] < len(C) and 0 <= l["to"] < len(C), "endpoint")
        require(len(l["shift"]) == 3 and all(type(x) is int for x in l["shift"]), "lift")
        adjacency[l["from"]].append(j)
    used = set()
    arcs = {}
    lengths = []
    for i,word in enumerate(WORDS):
        current, chain, seen = i, [], set()
        while len(adjacency[current]) == 1:
            require(current not in seen, "auxiliary cycle")
            seen.add(current)
            j, = adjacency[current]
            chain.append(j)
            current = L[j]["to"]
            require(current >= 32, "early return")
        require(len(adjacency[current]) == 2, "two exits")
        s,t = word[2:4]
        for j in adjacency[current]:
            target = L[j]["to"]
            require(target < 32 and WORDS[target][:4] == word[1:], "window mismatch")
            require((i,target) not in arcs, "duplicate")
            p = chain+[j]
            lengths.append(len(p))
            used.update(p)
            drift = tuple(sum(L[k]["shift"][d] for k in p) for d in range(3))
            require(drift == (1+(s-t)//2, 1, (s+t)//2), "displacement")
            lo,hi = (sum(L[k]["return"][d] for k in p) for d in (0,1))
            arcs[i,target] = (lo,hi,drift)
    require(len(arcs) == 64 and used == set(range(len(L))), "incomplete edge set")
    coarse = []
    for path,(a,b) in zip(data["paths"], product((0,31),repeat=2)):
        current = a
        route = []
        for j in path:
            require(0 <= j < len(L) and L[j]["from"] == current, "coarse adjacency")
            target = L[j]["to"]
            if target < 32:
                require((a,target) in arcs, "coarse arc")
                route.append((a,target))
                a = target
            current = target
        require(len(route) == 32 and current == b, "coarse endpoint or length")
        coarse.append(route)
    require(coarse[0] == [(0,0)]*32 and coarse[3] == [(31,31)]*32, "loop")
    require(set(coarse[1]+coarse[2]) == set(arcs), "Euler circuit")
    rows = [max(arcs[i, (2*i+d)%32][1] for d in (0,1)) for i in range(32)]
    mean = F(sum(rows),32*U)
    worst = F(max(rows),U)
    fastest_lower = F(min(x[0] for x in arcs.values()),U)
    # Positive initial part of 2 atanh(1/3).
    log_lower = 2*sum(F(1,(2*k+1)*3**(2*k+1)) for k in range(16))
    require(log_lower / mean > F(43,1000), "entropy threshold")
    require(max(lengths)<=19 and 3*F(24,25)**(max(lengths)-1)>F(143,100),
            "insufficient cone expansion")
    # 01010 and 10101 are the two alternating windows.
    const = [arcs[i,i] for i in (0,31)]
    alt = [arcs[10,21],arcs[21,10]]
    require(all(F(15793,1000)<F(x[0],U)<F(x[1],U)<F(15890,1000)
                for x in const), "constant times")
    require(all(F(x[0],U)>F(16097,1000) for x in alt), "alternating times")
    m,l,u = F(1000,16097),F(1000,15890),F(1000,15793)
    a,b = F(622,10000),F(629,10000)
    require(m<a<b<l<u and l*(b-m)/(u-m)>F(4,100), "inner triangle")
    return dict(rectangles=len(C),links=len(used),section_rectangles=32,
        first_return_arcs=len(arcs),all_first_return_shifts_verified=True,
        max_links_per_return=max(lengths),
        min_expansion_lower=decimal(3*F(24,25)**(max(lengths)-1)),
        constant_ticks=[x[:2] for x in const], alternating_ticks=[x[:2] for x in alt],
        inner_triangle_vertices_units_1e_4=[[622,622,0],[629,629,400],[629,629,-400]],
        min_time_lower=decimal(fastest_lower),max_time_upper=decimal(worst,True),
        mean_upper_ticks_sum=sum(rows),mean_time_upper=decimal(mean,True),
        entropy_lower_uniform=decimal(log_lower/worst),
        entropy_lower_bernoulli=decimal(log_lower/mean),
        row_upper_ticks=rows)

if __name__ == "__main__":
    raw = (Path(sys.argv[1]) if len(sys.argv)>1 else DEFAULT).read_bytes()
    report = analyze(json.loads(raw))
    report["sha256"] = hashlib.sha256(raw).hexdigest()
    print(json.dumps(report,indent=2))
