"""Exact replay of the record sorting, count phases and index erasure.

The small control uses bitonic comparators. The quadratic proof uses the AKS
size theorem for the same comparison and scan construction.
"""
from fractions import Fraction as Q
from itertools import product
from random import Random
import json


def exchanges(width):
    step=2
    while step<=width:
        gap=step//2
        while gap:
            for i in range(width):
                j=i^gap
                if i<j:
                    yield i,j,(i & step)==0
            gap//=2
        step*=2


def route(queries,table,count):
    size=len(table)
    assert 0<=len(queries)<=size and size & (size-1)==0
    marker_type=int(count)
    query_type=1-marker_type
    query_rows=[(0,q,query_type,0) for q in queries]
    table_rows=[(0,k,marker_type,value) for k,value in enumerate(table)]
    garbage=[(1,0,0,0)]*(size-len(queries))
    records=query_rows+table_rows+garbage
    saved=records.copy()
    swaps=[]
    for i,j,forward in exchanges(2*size):
        swap=records[i][:3]>records[j][:3] if forward else records[i][:3]<records[j][:3]
        if swap:
            records[i],records[j]=records[j],records[i]
        swaps.append((i,j,swap))
    assert [v[:3] for v in records]==sorted(v[:3] for v in records)
    lane=[0]*len(records)
    carried=0
    for i,(inactive,key,kind,value) in enumerate(records):
        if inactive:
            continue
        if kind==marker_type:
            if count:
                lane[i],carried=carried,0
            else:
                carried=value
        elif count:
            carried+=1
        else:
            lane[i]=carried
    for i,j,swap in reversed(swaps):
        if swap:
            lane[i],lane[j]=lane[j],lane[i]
            records[i],records[j]=records[j],records[i]
    assert records==saved
    return lane[len(queries):len(queries)+size] if count else lane[:len(queries)]


def main():
    rng=Random(30711)
    cases=0
    for size in (2,4,8,16,32):
        seqs=[]
        if size<=4:
            seqs.extend(keys for r in range(size+1) for keys in product(range(size),repeat=r))
        seqs.extend(rng.choices(range(size),k=rng.randrange(size+1)) for _ in range(70))
        seqs.extend([[k]*size for k in range(size)])
        table=[rng.randrange(2**19) for _ in range(size)]
        phases=[Q(i*i+1,3*i+1) for i in range(size)]
        for q in seqs:
            assert route(q,table,False)==[table[i] for i in q]
            h=route(q,table,True)
            assert h==[q.count(i) for i in range(size)]
            assert sum(a*b for a,b in zip(h,phases))==sum(phases[i] for i in q)
            cases+=1

    erased=0
    for n in (2,4,8,16,32):
        for _ in range(50):
            weights=[rng.randrange(51) for _ in range(n)]
            if sum(weights)==0:
                weights[0]=1
            valid=[]
            base={}
            for x,weight in enumerate(weights):
                w=1
                while w*sum(weights)<n*weight:
                    w*=2
                base[1,x]=len(valid)
                valid.extend((1,x,z) for z in range(w))
            addresses=valid+[(0,0,t) for t in range(len(valid),4*n)]
            assert len(set(addresses))==4*n
            for t,(v,x,z) in enumerate(addresses):
                assert t^((base.get((v,x),0)+z)%(4*n))==0
                erased+=1
    return {"sorted_batches_and_count_phases":cases,
            "seed_addresses_reversibly_erased":erased,
            "control_network":"bitonic; the proof uses the AKS size theorem"}


if __name__=="__main__":
    print(json.dumps(main(),indent=2))
