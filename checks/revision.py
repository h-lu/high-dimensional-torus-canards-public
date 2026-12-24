"""Algebra at the revised passages. These tests do not certify dynamics."""
from fractions import Fraction as Q

import sympy as s


def fixed_parameter():
    # Logarithmic change of the base at fixed epsilon, even when chi/x = 0.
    d, xi, eps = s.symbols("d xi eps", positive=True)
    for i in range(1, 11):
        for j in range(i//2+2):
            monomial = d**i*xi**j
            value = d*s.diff(monomial, d) - 2*xi*s.diff(monomial, xi)
            assert s.expand(value - (i-2*j)*monomial) == 0
            substitution = {xi: eps/d**2}
            direct = d*s.diff(monomial.subs(substitution), d)
            assert s.cancel(value.subs(substitution) - direct) == 0
    # For example, an epsilon term of chi contributes epsilon/x to u_P.
    assert s.simplify(d*s.diff(eps/d, d) + eps/d) == 0
    assert d*s.diff(0, d) == 0
    # Integration by parts in the variational equation.
    k, r, ell = s.symbols("k r ell", real=True)
    v = s.Function("v")(r)
    weight = s.exp(-r**2/(2*k))
    residual = k*v.diff(r, 2) - r*v.diff(r) + (ell/k-1)*v
    energy = k*v.diff(r)**2 + (1-ell/k)*v**2
    flux = k*v*v.diff(r)*weight
    assert s.simplify((residual*v+energy)*weight - flux.diff(r)) == 0
    assert s.simplify(energy.subs(ell, 0) - k*v.diff(r)**2 - v**2) == 0
    print("Fixed-epsilon derivative on monomials through d-degree 10 and zero.")
    print("Gaussian integration by parts including l=0.")


def mixed_slopes():
    tp, tq, p, q, a = s.symbols("f_theta f_s P Q f_u")
    # The derivative of the lift is positive under the paper's bounds.
    tau = (tp+tq*p)/(1-a*q)
    assert s.cancel(tau - (tp+tq*p+a*q*tau)) == 0
    for letter in ("a", "b"):
        f0, fs, fu = s.symbols(f"{letter}0 {letter}s {letter}u")
        update = f0+fs*p+fu*q*tau
        if letter == "a":
            slope = (f0+fs*p)/tau+fu*q
            assert s.cancel(tau*slope - update) == 0
        else:
            slope = ((1-a*q)*(f0+fs*p)+fu*q*(tp+tq*p))/(1-a*q)
            assert s.cancel(slope-update) == 0
    d, halfwidth, error = Q(1, 128), Q(1, 8), Q(7, 24)
    # Infinity norm pointwise, then a separate boundary estimate in parameter space.
    assert d*d/2 > (d*error)**2
    assert halfwidth-d == Q(15, 128) > error*(halfwidth+d)
    print("Mixed slopes at initial and terminal phases and both first-iterate margins.")


def controls():
    # Unknown moment ratios satisfy x < y < z on the ordered supports.
    l0, l1, l2, x, gap1, gap2 = s.symbols("L0 L1 L2 x a b", positive=True)
    y, z = x+gap1, x+gap1+gap2
    r0, r1, r2 = l0*y, l1*x, l2*z
    denominator = s.factor(1-(r1/r2)*(l2/l1))
    second = s.factor(-(r0/r2 - (r1/r2)*(l0/l1))/denominator)
    first = s.factor(-l0/l1-second*l2/l1)
    assert denominator.is_positive and first.is_negative and second.is_negative
    assert s.cancel(l0+l1*first+l2*second) == 0
    assert s.cancel(r0+r1*first+r2*second) == 0
    print("Two moment equations with normalized positive denominator and ordered ratios.")


def transport():
    # Change future integration variable s_new=s_old-1.
    t, u, z, height, net = s.symbols("theta s z Ls Lambda")
    eps = s.Symbol("eps", positive=True)
    phase = t+(u+1-z)/eps
    assert s.simplify(phase - (t+(u-z)/eps+1/eps)) == 0
    assert s.simplify(phase - (t+(u-z)/eps-1/eps)) == 2/eps
    lz = s.Symbol("Lz")
    assert s.expand((lz-(height+net))/eps-(lz-height-net)/eps) == 0
    # Positive kernel mass and strictly positive series weights in the
    # contracting case. Check signs for both amplitudes and the zero graph.
    mass, previous, gain = s.symbols("mass previous J", positive=True)
    for b0 in (-1, 0, 1):
        b = b0*s.sqrt(eps)*s.exp(-gain/eps)
        forcing_integral = b*mass
        series = forcing_integral+s.exp(-1/(2*eps))*b*previous
        assert s.sign(forcing_integral) == s.sign(series) == b0
    rate = -s.Rational(1, 2)-s.cos(2*s.pi*u)
    lo, hi = s.Rational(1, 3), s.Rational(2, 3)
    assert s.integrate(rate, (u, 0, 1)) == -s.Rational(1, 2)
    assert s.integrate(rate, (u, lo, hi)) == s.sqrt(3)/(2*s.pi)-s.Rational(1, 6)
    assert rate.diff(u).subs(u, lo) == s.pi*s.sqrt(3)
    # In the neutral case the constant is chosen at the cut for a given phase.
    G = s.Function("G")
    theta0, omega = s.symbols("theta0 Omega")
    shifted = G(t)-G(theta0)
    assert shifted.subs(t, theta0) == 0
    assert s.expand(shifted.subs(t, t+omega)-shifted - G(t+omega)+G(t)) == 0
    print("Future-to-past shift, contraction signs {-1,0,1}, gain, neutral translation.")


def coefficients():
    # Independent of the direct characteristic-polynomial test in bridge.py.
    j = s.Rational(3, 4)
    dD = s.Matrix([[-j/4, 0, 0, 0], [-j/4, 0, 0, 0],
                   [-s.Rational(1, 2), 0, 0, s.Rational(1, 2)], [0, 0, j, -1]])
    left, right = s.Matrix([[0, 1, -1, 0]]), s.Matrix([-1, 1, 0, 0])
    assert (left*right)[0] == 1
    fast = (left*dD*right)[0]
    central = dD.trace()-fast
    assert fast == -s.Rational(5, 16) and central == -s.Rational(7, 8)
    beta, gamma, eta = -1, -s.Rational(1, 2), s.Rational(1, 64)
    level = -2*(central-beta)
    assert level == -s.Rational(1, 4)
    assert (gamma-2*eta/beta)/2 == -s.Rational(15, 64)
    m, q = s.symbols("m Q")
    assert s.expand(central-beta+m/64-q/2 - ((m/32-q)-level)/2) == 0
    print("Spectral pairing -5/16, central sum -7/8, offset 1/8, level -1/4, cubic -15/64.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    fixed_parameter()
    mixed_slopes()
    controls()
    transport()
    coefficients()
    print("PASS")
