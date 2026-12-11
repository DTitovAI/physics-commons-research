"""Exact binary stabilizer algebra for the periodic Xu--Xu trivariate bicycle code."""
from collections import deque
from itertools import product


def bits(mask):
    while mask:
        first = mask & -mask
        yield first.bit_length()-1
        mask ^= first


class Basis:
    def __init__(self):
        self.pivots = {}

    def reduce(self, value):
        for index in sorted(self.pivots, reverse=True):
            if (value >> index) & 1:
                value ^= self.pivots[index]
        return value

    def add(self, value):
        value = self.reduce(value)
        if not value:
            return False
        self.pivots[value.bit_length()-1] = value
        return True


class Code:
    def __init__(self, L):
        self.L = L
        self.volume = L**3
        self.size = 2*self.volume
        shapes = [((0,0,0),(1,0,0),(0,1,0)), ((0,0,0),(1,1,0),(0,0,1))]
        self.moves = [sum(1 << self.site(x+dx,y+dy,z+dz) for dx,dy,dz in shape)
                      for shape in shapes for z,y,x in product(range(L), repeat=3)]
        self.incident = [[] for _ in range(self.volume)]
        for q, move in enumerate(self.moves):
            for i in bits(move):
                self.incident[i].append(q)
        self.x_stabilizers = [self.moves[self.volume+i] | (self.moves[i] << self.volume)
                              for i in range(self.volume)]
        self.z_stabilizers = [self.mirror(v) for v in self.x_stabilizers]
        self.x_logicals = self.quotient()
        initial_z = [self.mirror(x) for x in self.x_logicals]
        matrix = [self.pair(x, initial_z) for x in self.x_logicals]
        self.z_logicals = []
        dual = self.invert(matrix)
        for col in range(len(matrix)):
            self.z_logicals.append(self.combine(initial_z, (j for j,r in enumerate(dual) if r >> col & 1)))
        assert all(self.pair(x, self.z_logicals) == 1 << j for j,x in enumerate(self.x_logicals))
        self.labels = [self.pair(1 << q, self.z_logicals) for q in range(self.size)]

    def site(self,x,y,z):
        L = self.L
        return (x%L) + L*((y%L)+L*(z%L))

    def coordinates(self,site):
        return (site % self.L, (site//self.L) % self.L, site//(self.L**2))

    def mirror(self,word):
        result = 0
        for q in bits(word):
            s, p = divmod(q,self.volume)
            x,y,z = self.coordinates(p)
            result |= 1 << ((1-s)*self.volume+self.site(-x,-y,-z))
        return result

    @staticmethod
    def combine(items, indices):
        value = 0
        for i in indices:
            value ^= items[i]
        return value

    @staticmethod
    def pair(x, vectors):
        return sum(((x & v).bit_count()%2) << i for i,v in enumerate(vectors))

    @staticmethod
    def invert(matrix):
        m = len(matrix)
        rows = [r | (1 << (i+m)) for i,r in enumerate(matrix)]
        for i in range(m):
            pivot = next(j for j in range(i,m) if (rows[j] >> i)&1)
            rows[i], rows[pivot] = rows[pivot], rows[i]
            for j in range(m):
                if j != i and (rows[j] >> i)&1:
                    rows[j] ^= rows[i]
        return [r >> m for r in rows]

    def quotient(self):
        images = {}
        stabilizers = Basis()
        for s in self.x_stabilizers:
            assert self.combine(self.moves,bits(s)) == 0
            stabilizers.add(s)
        rep = []
        for q, syndrome in enumerate(self.moves):
            word = 1 << q
            while syndrome:
                i = syndrome.bit_length()-1
                if i not in images:
                    images[i] = syndrome,word
                    break
                old_s,old_w = images[i]
                syndrome ^= old_s
                word ^= old_w
            if not syndrome and stabilizers.add(word):
                rep.append(word)
        self.check_rank = len(images)
        assert len(rep) == self.size - 2*self.check_rank
        return rep

    def neighbors(self, syndrome, cap):
        if syndrome.bit_count()+3 <= cap:
            candidates = range(self.size)
        else:
            candidates = sorted({q for i in bits(syndrome) for q in self.incident[i]})
        for q in candidates:
            after = syndrome ^ self.moves[q]
            if after.bit_count() <= cap:
                yield q,after

    def component(self, cap, keep=False):
        labels = {0:0}
        queue = deque([0])
        parents = {0:None}
        edges = 0
        while queue:
            s = queue.popleft()
            for q,v in self.neighbors(s,cap):
                edges += 1
                val = labels[s] ^ self.labels[q]
                if v not in labels:
                    labels[v] = val
                    if keep:
                        parents[v] = (s,q)
                    queue.append(v)
                elif val != labels[v]:
                    def trace(u):
                        path = []
                        while u:
                            u,k = parents[u]
                            path.append(k)
                        return path
                    path = (trace(s)[::-1]+[q]+trace(v)) if keep else None
                    return labels,edges,path,False
        return labels,edges,None,True

    def path_summary(self,path):
        syndrome = logical = peak = 0
        for q in path:
            syndrome ^= self.moves[q]
            logical ^= self.labels[q]
            peak = max(peak,syndrome.bit_count())
        return syndrome,logical,peak
