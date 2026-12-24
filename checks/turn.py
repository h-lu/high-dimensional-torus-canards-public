"""Enclose the minimum of the level function using secants in m.
Strict convexity in m and unimodality in ell are proved analytically.
"""
from flint import arb, ctx
import annulus


def value(ell):
    m, q, phi, *_ = annulus.quantities(ell)
    return m, phi


def verify():
    ctx.prec = 224
    annulus.TOL = arb(2) ** -134
    # Strict decrease followed by strict increase gives a (0,12) bracket.
    assert value(4)[1] < 0 and value(4)[1] < value(12)[1]
    # At each step all endpoints are dyadic and compared using balls.
    left, right = arb(0), arb(12)
    for _ in range(88):
        a = (3 * left + right)/4
        b = (left + 3 * right)/4
        fa = value(a)[1]
        fb = value(b)[1]
        if fa < fb:
            right = b
        else:
            assert fa > fb
            left = a
    width = right - left
    assert width < arb("2e-10")
    m0, f0 = value(left - width)
    m1, f1 = value(left)
    m2, f2 = value(right)
    slope = (f1 - f0)/(m1 - m0)
    assert slope < 0 and m0 < m1 < m2
    # Convexity in m: the secant extended to the right is a minorant.
    lo = f1 + slope * (m2 - m1)
    hi = f1.union(f2)
    assert hi - lo < arb("1e-19") and hi < -arb(1)/4
    print("Minimum of Phi = m/32 - q, 224-bit Arb arithmetic, 88 steps")
    print("energy left   ", left.str(38))
    print("energy right  ", right.str(38))
    print("Phi lower     ", lo.str(35))
    print("Phi upper ball", hi.str(35))
    print("exterior slope", slope.str(26))
    print("PASS")


if __name__ == "__main__":
    verify()
