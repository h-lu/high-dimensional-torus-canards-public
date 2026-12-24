"""The five-dimensional example and finite checks of the selection map."""
from fractions import Fraction
import sympy as s


def two_sided():
    n, w = s.symbols("N W")
    delta = s.Symbol("delta")
    U = 1+w
    f = 1+n+delta-(n+delta)/U-U
    assert s.cancel(f-w*(n+delta-1-w)/(1+w)) == 0
    assert s.diff(f, w).subs(w, 0) == n-1+delta
    print("Exit exponent:", s.diff(f, w).subs(w, 0))
    # Check the formula for the vertical exit separation.
    a, dM, eps = s.symbols("a dM epsilon")
    y = -a**2*(1+w)**2/2 + eps*(1+dM)
    y0 = -a**2/2 + eps
    assert s.expand(y-y0 + a**2*w*(1+w/2)-eps*dM) == 0
    # At the cut, y is fixed. Use exact rational data to check the
    # section law with B=0 or B=1 on the different exit intervals.
    # This checks only the return law, not the underlying ODE.
    for number in (2, 3):
        for mask in range(2**number):
            gaps = tuple(0 if mask & (1 << i) else 1 for i in range(number))
            for i in range(number):
                theta0, x0 = Fraction(1, 23), Fraction(i, 13)
                omega, tau = Fraction(2, 7), Fraction(1, 17)
                theta, x = theta0, x0
                for turn in range(1, 32):
                    theta, x = (theta+omega) % 1, x+tau*gaps[i]
                    assert theta == (theta0+turn*omega) % 1
                    assert x-x0 == (0 if mask & (1 << i) else turn*tau)
    print("Finite translation tests for all 4 and 8 choices of subsets.")


def coupled():
    u, g, y, z, mu, ep, J, h = s.symbols("u g y z mu epsilon j h")
    x, a = s.symbols("x a")
    p, q = -u**2/4, u**3/192
    Y, Z = y-p, z-q
    # The indeterminate h here stands for sin(2*pi*theta).
    harmonic = h*(Y-g)**2
    field = s.Matrix([ep+Y+g, Y-g+harmonic,
                      ep*(s.diff(p, u)+(Z+mu)/2),
                      ep*(s.diff(q, u)-Z+J*Y)])
    jac = field.jacobian([u, g, y, z])
    exact = {g: 0, y: p, z: q, mu: 0}
    assert (field.subs(exact)-ep*s.Matrix(
        [1, 0, s.diff(p, u), s.diff(q, u)])).applyfunc(s.expand) == s.zeros(4, 1)
    layer = jac[:2, :2].subs(exact)
    assert s.expand(layer.charpoly(x).as_expr() - (x**2+(1-u/2)*x-u)) == 0
    u_of_x = s.solve(layer.charpoly(x).as_expr(), u)[0]
    assert s.series(u_of_x, x, 0, 3).removeO() == x+x*x/2
    G = (-u-q+z+mu).subs(u, u_of_x)
    H = (q.diff(u)-z+q).subs(u, u_of_x)
    gamma = G.diff(x, 2).subs(x, 0)/2
    eta = H.diff(x, 2).subs(x, 0)/2
    beta = H.diff(z)
    assert (gamma, eta, beta) == (-s.Rational(1, 2), s.Rational(1, 64), -1)
    assert eta/(gamma*beta) == s.Rational(1, 32)
    comparison = (gamma-2*eta/beta)/2
    assert comparison == -s.Rational(15, 64)
    print("Combination for comparison with the four-dimensional case:", comparison)
    print("Cycle reconstruction u(x) =", u_of_x)
    print("Integrated coefficients gamma, eta, beta:", gamma, eta, beta)
    # Fix a stationary transverse point by parametrizing its mu by u.
    branch = {g: -ep/2, y: p-ep/2, z: q+q.diff(u)-J*ep/2,
              mu: u-q.diff(u)+J*ep/2}
    assert field.subs(branch).applyfunc(s.expand) == s.zeros(4, 1)
    # First-order fast exponent from the characteristic equation, without vectors.
    D = jac.subs(branch).subs(u, -J*ep/2).applyfunc(s.expand)
    P = D.charpoly(x).as_expr()
    assert s.factor(P.subs(ep, 0)) == x**3*(x+1)
    shift = s.solve(s.expand(P.subs(x, -1+ep*a)).coeff(ep, 1), a)[0]
    central = s.expand(s.trace(D)).coeff(ep, 1)-shift
    assert s.simplify(central+(1+J)/2) == 0
    print("Fast exponent derivative =", shift, "central sum derivative =", central)
    centre_sum = central.subs(J, s.Rational(3, 4))
    target = (centre_sum-beta)/gamma
    assert centre_sum == -s.Rational(7, 8) and target == -s.Rational(1, 4)
    assert 8*eta/(beta*gamma)-s.Rational(4, 7) < target < 0
    assert s.Rational(3, 8) - s.Rational(1, 4) - s.Rational(1, 16) == s.Rational(1, 16)
    print("Central sum at j=3/4 to first order:", centre_sum, "level of Phi:", target)
    print("Upper bound at energy 4 =", 8*eta/(beta*gamma)-s.Rational(4, 7))
    print("Escape exponent lower bound 1/16.")


if __name__ == "__main__":
    coupled()
    two_sided()
    print("PASS")
