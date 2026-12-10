"""Integer orbit graph of an even periodic blockade chain, anchored at a Néel state."""
from collections import Counter
from fractions import Fraction


class OrbitChain:
    def __init__(self, length):
        assert length >= 6 and length % 2 == 0
        self.length = length
        self.mask = (1 << length)-1
        self.neel = sum(1 << j for j in range(1, length, 2))
        shells = [[] for _ in range(length+1)]
        sizes = [[] for _ in shells]
        self.index = {}

        def cyclic_states(i, bits):
            if i >= length:
                if not (bits & 1 and bits >> (length-1)):
                    yield bits
                return
            yield from cyclic_states(i+1, bits)
            yield from cyclic_states(i+2, bits | (1 << i))

        for bits in cyclic_states(0, 0):
            if bits in self.index:
                continue
            k = (self.neel ^ bits).bit_count()
            reflected = sum(((bits >> i) & 1) << ((-i) % length) for i in range(length))
            orbit = set()
            a, b = bits, reflected
            for _ in range(length//2):
                orbit.update((a,b))
                a = ((a << 2) & self.mask) | (a >> (length-2))
                b = ((b << 2) & self.mask) | (b >> (length-2))
            idx = len(shells[k])
            shells[k].append(min(orbit))
            sizes[k].append(len(orbit))
            for s in orbit:
                self.index[s] = idx
        self.shells, self.sizes = shells, sizes
        self.up = [[Counter() for _ in block] for block in shells]
        self.down = [[Counter() for _ in block] for block in shells]
        for k, block in enumerate(shells):
            for i, s in enumerate(block):
                for bit in range(length):
                    if (s >> ((bit+1) % length)) & 1 or (s >> ((bit-1) % length)) & 1:
                        continue
                    endpoint = s ^ (1 << bit)
                    target = self.down if (s ^ self.neel) & (1 << bit) else self.up
                    target[k][i][self.index[endpoint]] += 1
        for k in range(length):
            for i,counts in enumerate(self.up[k]):
                for j, count in counts.items():
                    assert sizes[k][i]*count == sizes[k+1][j]*self.down[k+1][j][i]
        self.fsa = [[1]]
        for k in range(1,length+1):
            self.fsa.append(self.apply(self.down[k], self.fsa[-1]))
        assert all(min(block)>0 for block in self.fsa)

    @staticmethod
    def apply(rows, amplitudes):
        return [sum(coeff*amplitudes[j] for j,coeff in row.items()) for row in rows]

    def dot(self, k, u, v):
        return sum(n*x*y for n,x,y in zip(self.sizes[k],u,v))

    def candidate(self, spec):
        assert set(spec)=={"scale","overrides"} and type(spec["scale"]) is int and spec["scale"]>0
        rows = spec["overrides"]
        assert len(rows)<=12000
        output = [[a*spec["scale"] for a in block] for block in self.fsa]
        seen = set()
        for mask, amp in rows:
            assert mask in self.index and mask not in seen and type(amp) is int and 0 < amp < 10**40
            seen.add(mask)
            k = (mask ^ self.neel).bit_count()
            j = self.index[mask]
            assert mask == self.shells[k][j]
            output[k][j] = amp
        return output

    def measure(self, blocks):
        norm = [self.dot(k,p,p) for k,p in enumerate(blocks)]
        overlap = [Fraction(self.dot(k,p,self.fsa[k])**2,
                            norm[k]*self.dot(k,self.fsa[k],self.fsa[k]))
                   for k,p in enumerate(blocks)]
        loss = [Fraction(0) for p in blocks]
        hops = []
        for k in range(self.length):
            forward = self.apply(self.down[k+1],blocks[k])
            backward = self.apply(self.up[k],blocks[k+1])
            cross = self.dot(k+1,blocks[k+1],forward)
            assert cross == self.dot(k,blocks[k],backward)
            hop = Fraction(cross**2,norm[k]*norm[k+1])
            hops.append(hop)
            loss[k] += Fraction(self.dot(k+1,forward,forward),norm[k])-hop
            loss[k+1] += Fraction(self.dot(k,backward,backward),norm[k+1])-hop
        assert min(loss)>=0
        return sum(loss)/len(norm), overlap, loss, hops
