"""Finite checks for three separate mechanisms, with no ODE integration."""
from fractions import Fraction as Q
from math import gcd
from flint import arb, ctx


def mixed():
    p, C, D, E, r = Q(1, 4), Q(1, 8), Q(3, 16), Q(1, 16), Q(17, 128)
    g, m, M = C/(1-C*p), (1-C*p)/(1+C*p), (1+C*p)/(1-C*p)
    J = g*M
    q = D*(1+p*g)+p*g
    tests = {
        "range": 1-r-D, "base": 1-C*p, "slope": p*m-E-D*p*M, "sup contraction": 1-q,
        "derivative contraction": 1-(D*(M+p*J)+p*J)/m,
    }
    assert all(v > 0 for v in tests.values())
    assert q == Q(7, 31)
    error = q/(1-q)
    assert error == Q(7, 24)
    assert error**2 < Q(1, 2) and Q(15, 128) > error*r
    print("Mixed transition certificate")
    for name, val in tests.items():
        print(name, "margin", val)
    print("q", q, "error factor", error)


def separated():
    # Analytic unit test of the two moment equations for three translates
    # of the same positive bump and a phase-independent forcing.
    # At exponential rate c the common integral cancels. No approximation
    # of a discontinuous pulse by a smooth one is being made.
    ctx.prec = 192
    print("Compensation factors for three identical smooth bumps, b=1")
    print("eps       lambda1 / amplitude       lambda2 / amplitude")
    for j in (1, 4, 16, 64, 256, 1024):
        eps = 1/arb(j)
        u = (1 + 4*eps).sqrt()
        a, b = -2/(1+u), (1+u)/(2*eps)
        # J_1,J_0,J_2 are centred at 1/4,1/2,3/4.
        # Divide the first moment by L_1 and the other by R_2.
        x, y = (a/4).exp(), (-b/4).exp()
        assert 0 < x < 1 and 0 < y < 1 and x*y < 1
        # lambda1 + x + x^2 lambda2 = 0
        # y^2 lambda1 + y + lambda2 = 0
        left, right = -x/(1+x*y), -y/(1+x*y)
        assert left < 0 and right < 0
        assert (left+x+x*x*right).contains(0)
        assert (y*y*left+y+right).contains(0)
        assert y*y*left+y > 0
        print("1/"+str(j), left.str(14), right.str(14))
    assert abs(left + (arb(-1)/4).exp()) < arb("0.0003")
    assert abs(right) < arb("1e-110")


def rotation():
    ctx.prec = 192
    print("Neutral rational rotation finite checks")
    total = 0
    for q in range(1, 26):
        for p in range(q):
            if gcd(p, q) != 1:
                continue
            f = [Q((i+2)**2, q+1) for i in range(q)]
            mean = sum(f)/q
            f = [v-mean for v in f]
            g = [sum(j*f[(i+j*p) % q] for j in range(q))/q for i in range(q)]
            assert all(g[(i+p) % q]-g[i] == f[i] for i in range(q))
            total += 1
    print(total, "rational rotations, all q <= 25")
    root = arb(3).sqrt()
    J = root / (2*arb.pi()) - arb(1)/6
    B = (2/root).sqrt()
    assert arb("0.1089") < J < arb("0.1091")
    assert arb("1.0745") < B < arb("1.0747")
    print("Gain exponent       ", J.str(32))
    print("Prefactor multiplier", B.str(32))
    # First omitted Liouville digit. q_n / q_(n+1) = q_n**(-n).
    from math import factorial
    for n in range(3, 200):
        assert factorial(n+1)-factorial(n) == n*factorial(n)
    print("Logarithmic exponent identity checked for n=3,...,199.")


if __name__ == "__main__":
    mixed()
    separated()
    rotation()
    print("PASS")
