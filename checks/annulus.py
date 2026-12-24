"""Ball enclosures for the oval integrals and coexistence example.

Run with Python 3 and python-flint 0.9.0. No data files are needed.
The proof of existence in the paper uses analytic inequalities only.
"""
from fractions import Fraction
from flint import arb, acb, ctx

ctx.prec = 160
TOL = arb(2) ** -85


def integrals(energy):
    """Return A, A', E and the left endpoint in w=ell+1+s.

    Here ell-V(s) = w-exp(w-ell-1).  Substitute w=w0+delta on
    each half.  The radical is t times sqrt(s*(1-w0*exprel(delta)))
    where the local Python variable s denotes the signed half-width.
    """
    ell = arb(energy)
    assert ell > 0
    z = -(-ell - 1).exp()
    roots = [-z.lambertw(0), -z.lambertw(-1)]
    assert 0 < roots[0] < 1 < roots[1]
    centre = (roots[0] + roots[1]) / 2
    values = [arb(0), arb(0), arb(0)]
    for w0 in roots:
        s = centre - w0
        width = abs(s)

        def integrand(t, analytic):
            # w = w0 + s t^2.  w0 = exp(w0 - ell - 1).
            # (exp(z)-1)/z = 1F1(1,2,z), including z=0.
            delta = s * t**2
            if not delta.contains(0):
                relative = delta.expm1() / delta
            elif abs(delta) < arb("0.5"):
                relative = delta.hypgeom_1f1(1, 2)
            else:
                # On very wide argument boxes enclose the entire function
                # using its integral on [0,1] before subdivision.
                bound = max(arb(0), delta.real.upper()).exp()
                relative = acb(arb(0, bound), arb(0, bound))
            factor = s * (1 - w0 * relative)
            radical = factor.sqrt(analytic=analytic)
            if index == 1:
                return width / radical
            value = 2 * width * t**2 * radical
            if index == 2:
                return (ell + 1 - w0 - delta).exp() * value
            return value

        for index in range(3):
            piece = acb.integral(
                integrand, 0, 1, rel_tol=TOL, abs_tol=TOL, eval_limit=100000
            )
            assert piece.is_finite() and piece.imag.contains(0), (ell, w0, piece)
            assert piece.real.rel_accuracy_bits() > 55, piece
            values[index] += piece.real
    return (*values, roots[0])


def quantities(ell):
    A, Ap, E, w_minus = integrals(ell)
    m = A / Ap
    q = 1 - A / E
    qprime = (1 - q) * (1 - q / m)
    phi = m / 32 - q
    assert arb(ell) / 2 < m < 2 * arb(ell)
    assert 0 < q < 1 and qprime > 0
    assert w_minus > 0
    return m, q, phi, w_minus, A / E


def enclose(x):
    return arb(x.numerator)/x.denominator


def residual(x):
    return quantities(enclose(x))[2] + arb(1)/4


def bracket(lo, hi, sign):
    """Strictly enclose one zero of Phi + 1/4 by 36 bisections."""
    lo, hi = Fraction(lo), Fraction(hi)
    assert sign*residual(lo) < 0 < sign*residual(hi)
    for _ in range(36):
        mid = (lo + hi)/2
        y = sign*residual(mid)
        assert y > 0 or y < 0, (mid, y)
        if y > 0:
            hi = mid
        else:
            lo = mid
    assert hi-lo < Fraction(1, 10**9)
    f0, f1 = residual(lo), residual(hi)
    assert sign*f0 < 0 < sign*f1
    print("attracting" if sign < 0 else "saddle")
    print("  energy bounds:", lo, hi)
    print("  in decimals:  ", enclose(lo).str(26), enclose(hi).str(26))
    print("  Phi+1/4:      ", f0.str(16), f1.str(16))


def verify():
    print("Phi=m/32-Q and the level -1/4 in the five-dimensional example")
    print("160-bit Arb quadrature with analytic endpoint factors")
    for ell in ["0.01", "0.25", "1", "4", "12", "24", "40", "48", "64"]:
        m, q, phi, _, gap = quantities(ell)
        # At high energies Q rounds to one at a short display precision.
        # Report 1-Q directly as A/E, before cancellation.
        assert (q+gap).contains(1) and gap > 0
        print(f"ell={ell:>4s}  m={m.str(16)}  1-Q={gap.str(16)}  Phi={phi.str(16)}")
    assert quantities(4)[2] < -arb(9)/28 < -arb(1)/4
    bracket(Fraction(1, 16), 4, -1)
    bracket(4, 64, 1)
    print("PASS")


if __name__ == "__main__":
    verify()
