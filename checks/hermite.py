"""Exact calculations of the local intersection coefficients by two independent bases.

Coefficients are stored in increasing powers. Uses only the standard library.
"""
from fractions import Fraction as F
from math import factorial, prod


def add(a, b):
    values = list(a) + [0] * max(0, len(b) - len(a))
    for j, bj in enumerate(b):
        values[j] += bj
    return values


def scale(a, c):
    return [c * x for x in a]


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            result[i+j] += ai * bj
    return result


def derivative(a):
    return [i * a[i] for i in range(1, len(a))]


def gaussian(a):
    return sum(a[i] * prod(range(1, i, 2)) for i in range(0, len(a), 2))


def hermite(n):
    h = [1]
    for _ in range(n):
        h = add([0] + h, scale(derivative(h), -1))
    return h


def invert(n, forcing, free=0):
    """Solve (d_tt - t d_t + n) u = forcing."""
    u = [F(0)] * (len(forcing) + 2)
    for i in range(len(forcing) - 1, -1, -1):
        rhs = forcing[i] - (i+1) * (i+2) * u[i+2]
        diagonal = n - i
        if diagonal:
            u[i] = F(rhs, diagonal)
        else:
            assert not rhs, ("nonzero obstruction", n, i, rhs)
            u[i] = free
    check = add(derivative(derivative(u)), [(n-j)*uj for j, uj in enumerate(u)])
    assert check == list(forcing) + [0, 0]
    return u[:-2]


def direct(n):
    H = hermite(n)
    norm = factorial(n)
    assert gaussian(multiply(H, H)) == norm
    assert gaussian([0] * n + H) == norm
    assert not any(gaussian([0] * j + H) for j in range(n))
    quadratic = multiply(H, derivative(H))
    Q = F(gaussian(multiply(H, quadratic)), norm)
    if n % 2:
        assert Q > 0
        return Q
    assert Q == 0
    W = invert(n, quadratic)
    assert not any(W[::2])
    cubic = derivative(multiply(H, W))
    D = F(gaussian(multiply(H, cubic)), norm)
    assert D < 0
    return D


def product_basis(n):
    norm = factorial(n)
    a = [F(norm**2, factorial(j)*factorial(n-j)*factorial(n-1-j)) for j in range(n)]
    if n % 2:
        return a[(n-1)//2]
    terms = []
    for j, aj in enumerate(a):
        m = 2*n-1-2*j
        bj = F(n+1, j+1) * aj
        terms.append(F(aj * bj * factorial(m), n - m))
    for j in range(n//2):
        assert terms[j] < 0 < terms[-j-1] < -terms[j]
        u, v = n-j, j+1
        assert -terms[j]/terms[-j-1] == F(
            factorial(2*u)*factorial(v)**2, factorial(2*v)*factorial(u)**2
        )
    return sum(terms) / norm


def verify():
    print("N\tcoefficient\texact value")
    for n in range(2, 41):
        q = direct(n)
        assert q == product_basis(n)
        if n <= 12:
            print(n, "Q" if n % 2 else "D", q, sep="\t")
        # The monic solution of the homogeneous equation must be H_n.
        assert invert(n, [0]*(n+1), free=1) == hermite(n)
    assert direct(2) == -24 and direct(3) == 18
    print("Two bases agree at N = 2,...,40, with all even-degree term pairs checked.")
    print("PASS")


if __name__ == "__main__":
    verify()
