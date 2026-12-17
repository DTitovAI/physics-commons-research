"""Two-state example from Physics Commons review #1406. Exact arithmetic."""
from fractions import Fraction as F
from itertools import product

def main():
    count = 0
    for i, j, T in product(range(1, 13), range(1, 13), (F(1, 7), F(1), F(11, 3))):
        p, q = F(i, 13), F(j, 13)
        x, y = (1+p-q)/(2*T), (1-p+q)/(2*T)
        assert min(x, y) > 0 and p + (y-x)*T == q
        assert T*(x+y) == 1 and T*(x+y)**2 == 1/T >= abs(p-q)/T
        assert T*(x+y)/2 == F(1, 2)
        for t in (F(0), T/2, T):
            m = p + (y-x)*t
            a, b = x/m, y/(1-m)
            pi = b/(a+b)
            assert pi*a == (1-pi)*b
        for m, k in product((2, 3, 7), (1, 2, 3)):
            cost = (T/m)*(x+y)**k
            stretched = T*((x+y)/m)**k
            assert cost == m**(k-1)*stretched
        count += 1
    print("two-state checks passed:", count)

if __name__ == "__main__":
    main()
