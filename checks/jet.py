"""Cross-check the Hermite coefficients via the time-one map at lambda=N.

A monomial (i,j,b) denotes w**i * eps**j * omega**b. All scalar arithmetic
is rational. The Taylor integration in fast time is exact at the requested
weights because the derivation raises relative weight by at least one.
The unknown omega is the coefficient of w**N in the physical x graph.
No Gaussian integrals enter the time-one recursion.  The first resonant
coefficient is compared with a separate monomial calculation.
"""
from fractions import Fraction as Q
from math import comb
from hermite import direct


def add(*terms):
    out = {}
    for term in terms:
        for key, c in term.items():
            out[key] = out.get(key, 0) + c
    return {key: c for key, c in out.items() if c}


def scale(a, m):
    return {key: c * m for key, c in a.items() if c * m}


def product(a, b, cap):
    out = {}
    for (i, j, p), c in a.items():
        for (ii, jj, pp), d in b.items():
            if i + ii + 2 * (j + jj) <= cap:
                key = i + ii, j + jj, p + pp
                out[key] = out.get(key, 0) + c * d
    return {key: c for key, c in out.items() if c}


def shift(a, dw=0, de=0, cap=10000):
    out = {}
    for (i, j, p), c in a.items():
        i, j = i + dw, j + de
        assert i >= 0 and j >= 0
        if i + 2 * j <= cap:
            out[i, j, p] = c
    return out


def derivative(a):
    return {(i-1, j, p): i*c for (i, j, p), c in a.items() if i}


def component(a, weight):
    return {key: c for key, c in a.items() if key[0]+2*key[1] == weight}


def moved(a, cap):
    # a(w + eps, eps, omega) - a(w, eps, omega)
    parts = []
    for (i, j, p), c in a.items():
        for r in range(1, min(i, cap-i-2*j)+1):
            parts.append({(i-r, j+r, p): c * comb(i, r)})
    return add(*parts)


def time_one(chi, psi, n, cap):
    """Return ((x(1)-chi)/eps, M(1)-psi) from the exact ODE.

    dx/dt = eps M, dw/dt = eps,
    dM/dt = (M-(n+1)) x + n w.
    """
    x, y = [chi], [psi]
    for r in range(cap):
        x.append(scale(shift(y[r], de=1, cap=cap+1), Q(1, r+1)))
        pieces = [product(x[i], y[r-i], cap) for i in range(r+1)]
        pieces.append(scale(x[r], -(n+1)))
        if r <= 1:
            pieces.append({(1-r, r, 0): Q(n)})
        res = {key: c for key, c in add(*pieces).items() if key[0]+2*key[1] <= cap}
        y.append(scale(res, Q(1, r+1)))
    return shift(add(*x[1:]), de=-1), add(*y[1:])


def defects(x, y, n, weight):
    p, q = time_one(x, y, n, weight)
    d1 = add(p, scale(shift(moved(x, weight+1), de=-1), -1))
    d2 = add(q, scale(moved(y, weight), -1))
    return d1, d2


def obstructions(n, last):
    chi = {(1, 0, 0): Q(1)}
    psi = {(0, 0, 0): Q(1)}
    unsolved = {}
    for weight in range(2, n+2*last+1):
        d1, d2 = defects(chi, psi, n, weight)
        r1, r2 = component(d1, weight-1), component(d2, weight)
        # First solve for the new x term in descending w degree,
        # retaining the omega freedom at exactly w^n.
        rhs = add(r2, scale(shift(r1, dw=1), -1), shift(derivative(r1), de=1))
        u = {}
        for i in range(weight, -1, -2):
            row = {key: c for key, c in rhs.items() if key[0] == i}
            if i == n:
                unsolved = add(unsolved, row)
                ui = {(n, 0, 1): Q(1)} if weight == n else {}
            else:
                ui = scale(row, Q(1)/(n-i))
            u = add(u, ui)
            rhs = add(rhs, scale(shift(derivative(derivative(ui)), de=1), -1))
        v = add(derivative(u), scale(r1, -1))
        chi, psi = add(chi, u), add(psi, v)
    # Substitute the completed trial back into the independent time-one step.
    d1, d2 = defects(chi, psi, n, weight)
    assert not d1 and d2 == unsolved, (n, weight, d1, d2, unsolved)
    assert all(i == n for (i, j, p) in d2)
    return [{p: c for (i, j, p), c in d2.items() if j == idx}
            for idx in range(last+1)]


def show(poly):
    return " + ".join(f"({v})omega^{p}" for p, v in sorted(poly.items())) or "0"


def verify():
    print("Time-one residuals as polynomials of omega, coefficient of w^N eps^j.")
    print("Unforced exact ratio and first nonzero index (all lower rows zero)")
    for n in range(2, 11):
        d = 2 if n % 2 else 3
        last = (d-1)*(n-1)//2
        obs = obstructions(n, last)
        assert not any(obs[:-1]) and obs[-1] == {d: direct(n)}
        print(f"N={n:2d}  j={last}  C_j = {show(obs[-1])}")
    print("PASS")


if __name__ == "__main__":
    verify()
