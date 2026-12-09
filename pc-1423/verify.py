"""Finite rational checks for the proof, including a quantified hypothetical advantage."""
from fractions import Fraction as Q
from itertools import product
from math import comb


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def test(v, bloch):
    axes = sum(abs(a)*(1+(1 if a>0 else -1)*t)/2 for a,t in zip(v,bloch))
    return axes + (1-sum(map(abs,v)))/2


def experiment():
    target = (Q(3,5), Q(4,5), Q(0))
    test_vector = tuple(Q(5,8)*a for a in target)
    states = [tuple(Q(sign if i==j else 0) for i in range(3))
              for j, sign in product(range(3), (-1,1))]
    h = lambda state: (1+dot(state,target))/2
    s = max(map(h,states))
    assert s == Q(9,10)
    # A hypothetical output with fidelity 19/20 is a valid density matrix.
    output = tuple(Q(9,10)*a for a in target)
    assert h(output) == Q(19,20) and dot(output,output) <= 1
    for state in states + [target, output, (Q(0),)*3]:
        assert test(test_vector,state) == (1+dot(test_vector,state))/2
        assert test(test_vector,state) == Q(3,16)+Q(5,8)*h(state)
    a, b = test(test_vector,output), max(test(test_vector,x) for x in states)
    assert (a,b) == (Q(25,32), Q(3,4))
    p, N, M, dimension = Q(1,100), 600, 80, 16
    retry = 1-(1-p)**N
    # A small rational lower bound avoids reporting very large integers.
    assert retry > Q(997,1000)
    ratio = Q(997,1000)*a/b
    assert ratio**M > dimension
    print("target Bloch vector (3/5,4/5,0), free stabilizer fidelity:",s)
    print("Pauli test, free / hypothetical output:", b, a)
    print("p=1/100, N=600, M=80, d=16: success amplification exceeds 997/1000")
    print("exact lower bound on all-pass ratio:", "("+str(ratio)+")^80 > 16")
    # Equation (3), after multiplying through and raising to the Mth power.
    # This proves the right hand side exceeds 0.9 without rounding 16^(-1/80).
    c = (sum(map(abs,target))-1)/2
    assert c == Q(1,5)
    assert (Q(997,1000)*(h(output)+c)/(s+c))**M > dimension
    print("Finite-copy bound (3) exceeds 9/10 using 48000 input batches of size k")
    assert ((h(output)+c)/(s+c))**M > 2*dimension
    assert 2*M/p == 16000
    print("Pooled bound (4) exceeds 9/10 at 16000 batches: (23/22)^80 > 32")


def trial_histories():
    count = 0
    for p in [Q(1,7), Q(2,3), Q(1)]:
        for k in range(1,9):
            for m in range(1,k+1):
                direct = sum(p**sum(z)*(1-p)**(k-sum(z))
                             for z in product([0,1],repeat=k) if sum(z)>=m)
                tail = sum(comb(k,j)*p**j*(1-p)**(k-j) for j in range(m,k+1))
                stopped = sum(comb(j-1,m-1)*p**m*(1-p)**(j-m) for j in range(m,k+1))
                assert direct == tail == stopped
                if k*p >= 2*m:
                    assert tail >= Q(1,2)
                count += 1
    print("Pooled Bernoulli tails and stopped-history identities:", count)


def dominance():
    # For a single qubit, tr(E rho) = (e_0 + e.r)/2 for E=(e_0 I+e.sigma)/2.
    # Test a grid of subnormalized physical effects, and pure and mixed catalysts.
    rates = [Q(k,4) for k in range(-4,5)]
    blochs = [r for r in product(rates,repeat=3) if dot(r,r)<=1]
    tested = 0
    for t in (Q(1,2),Q(1),Q(3,2)):
        for w in blochs:
            if dot(w,w)>min(t,2-t)**2:
                continue
            for r in blochs:
                pe = (t+dot(w,r))/2
                omega = t/2
                assert 0 <= pe <= 1 and omega >= pe/2
                tested += 1
    print("exact qubit effect/state comparisons for free replacement:",tested)


if __name__ == "__main__":
    experiment()
    trial_histories()
    dominance()
