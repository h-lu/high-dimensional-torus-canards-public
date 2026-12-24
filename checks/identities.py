"""Symbolic identities used in the passage and positive-energy calculations.

Every assertion is over the rationals with indeterminates.  We check
algebraic reductions, not existence of the smooth objects they use.
"""
import sympy as s


def zero(value):
    if isinstance(value, s.MatrixBase):
        for entry in value:
            zero(entry)
    else:
        assert s.cancel(value) == 0, value


def passage():
    x, b, F, G, H = s.symbols("x b F G H")
    eye = s.eye(3)
    nu = 1+x*b
    lin = eye + b*s.Matrix([1, 0, 0])*s.Matrix([[x, 1, 0]])
    # Central cluster. All complementary blocks are projected out.
    zero((lin-eye)*(lin-nu*eye))
    drift = (lin-nu*eye)*s.Matrix([F, G, H])
    zero(drift-b*s.Matrix([G, -x*G, -x*H]))
    zero((s.Matrix([[x, 1, 0]])*drift)[0])
    k, e = s.symbols("k e", nonzero=True)
    l, eps = s.symbols("l eps")  # the smaller speed may vanish
    v, u0 = k*l/e, l/e
    J = s.Matrix([[-k-l, e], [-v, 0]])
    zero(J*s.Matrix([1, u0]) + k*s.Matrix([1, u0]))
    zero(J.det()-k*l)
    zero(J.trace()+k+l)
    print("Fold projection, tangency, eigenvector and speed identities verified.")
    U, V = s.Function("U")(x), s.Function("V")(x)
    d1 = -u0*V-k*U.diff(x)
    d2 = e*U+x*V-eps*k*V.diff(x)
    op = x*V.diff(x)+(1-l/k)*V-eps*k*V.diff(x, 2)
    zero(d2.diff(x)+(e/k)*d1-op)
    for j in range(2, 25):
        basis = [x**i*eps**((j-1-i)//2) for i in range(j-1, -1, -2)]
        for monomial in basis:
            i = s.degree(monomial, x)
            result = op.subs(V, monomial).doit()
            rest = result-(i+1-l/k)*monomial
            if i < 2:
                zero(rest)
            else:
                zero(rest+k*i*(i-1)*monomial*eps/x**2)
    print("Trial polynomial operator symbolically and homogeneous stages 2 to 24.")


def ovals():
    R, Y, Z, alpha, d, j, t = s.symbols("R Y Z alpha d j t")
    half, small = s.Rational(1, 2), s.Rational(1, 64)
    chi = (1+alpha)/6
    g2, j2 = (d-1)/2, j/2+small
    W = s.Matrix([Y+R**2/2, -R, 0])
    increment2 = s.Matrix([(-s.Rational(7, 8)-d)*R+alpha*R*Y+chi*R**3,
                            d*Y+Z+g2*R**2, j*Y-Z+j2*R**2])
    N = increment2-W.jacobian([R, Y, Z])*W/2
    # t stands for h^2. Verify the relation of the log determinant
    # to the linear term in the first component.
    a = s.symbols("a")
    branch = s.Matrix([[1+t*a, 1, 0], [-t, 1+t*d, t], [0, t*j, 1-t]])
    zero(branch.det().expand().coeff(t, 1)-a-d)
    I = (s.exp(Y)*(R**2+2*Y-2)+2)/4
    grad = s.Matrix([I.diff(R), I.diff(Y), 0])
    zero(grad.dot(W))
    m2, m4, m = s.symbols("m2 m4 m")
    averages = {(2, 0): m2, (4, 0): m4, (0, 1): m2/2,
                (2, 1): -m4/6, (0, 2): m2-m4/12}

    def weighted(f):
        poly = s.Poly(s.cancel(f/s.exp(Y)), R, Y)
        return sum(coeff*averages[power] for power, coeff in poly.terms())

    # Average of dR/dt. The other three identities come from D times
    # a polynomial, where D = exp(Y).
    zero(W[0].subs({Y: -m/2, R**2: m}))
    for polynomial in [R, R**3, R*Y]:
        f = s.exp(Y)*polynomial
        zero(weighted(f.diff(R)*W[0]+f.diff(Y)*W[1]))
    zero(weighted(grad.dot(N))-half*(s.Rational(1, 8)+Z)*m2+m4/12)
    zero(N[2].subs({Y: -m/2, R**2: m})+Z-small*m)
    print("Central determinant, first integral and four averaged moment identities.")
    Q, mp, P = s.symbols("Q mp P")
    qp = (1-Q)*(1-Q/m)
    mat = s.Matrix([[-P*qp/2, P], [mp/64, -1]])
    zero(mat.det()+P*(mp/32-qp)/2)
    zero(mat.trace().subs(P, m/(1-Q))+1+(m-Q)/2)
    qstar = m/(2+m/4)
    zero(qp.subs(Q, qstar)*(2+m/4)**2-(2-m/4-3*m**2/16))
    ratio = s.cancel((qp.diff(Q)*qp+qp.diff(m)*mp)/qp)
    zero(ratio.subs(mp, 1)+(1-2*Q/m)*(1+1/(m-Q)))
    zero(1-2*qstar/m-m/(m+8))
    print("Averaged determinant, trace and comparison identities for Q'/m'.")


if __name__ == "__main__":
    passage()
    ovals()
    print("PASS")
