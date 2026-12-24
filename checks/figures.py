"""Reproduce Figure 2 from the oval formulas. No ODE integration.

Use --write to regenerate the TikZ data and the parameter table after an
intentional change. The normal check recomputes both files in memory.
The inequalities in the paper establish existence and normal types.
"""

from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re

from annulus import arb, ctx, enclose, quantities, residual


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "paper" / "ovaldata.tex"
SAMPLES = ROOT / "records" / "oval-samples.tsv"
# Rational endpoints also computed independently by annulus.bracket.
ROOTS = (
    ("Low", -1, Fraction(659441199439, 2**40), Fraction(329720599751, 2**39)),
    ("High", 1, Fraction(566825673751, 2**34), Fraction(283412836883, 2**33)),
)
N_SCALAR = 200
HALF_MESH = {"Low": 160, "High": 320}


def scalar(i: int) -> tuple[float, float]:
    """Uniform sampling in sqrt(ell), including the analytic endpoint."""
    x = arb(i) / 64
    if i == 0:
        return 0.0, 0.0
    phi = quantities(x*x)[2]
    assert phi.rel_accuracy_bits() > 46 and -1 < phi < 0
    return float(x), float(phi)


def midpoint_defect(points):
    """Largest sampled deviation from chords in each coordinate."""
    return tuple(max(abs(b - (a+c)/2) for a, b, c in zip(v[::2], v[1::2], v[2::2]))
                 for v in zip(*points))


def oval(ell, n: int):
    """Right half, top to bottom. Reflect for the left half.

    With w=1-Y_2, compute R^2/2=w-exp(s) for s=w-ell-1. Retain
    the parameter and the positive gap before formatting for TikZ.
    """
    z = -(-ell-1).exp()
    w0, w1 = -z.lambertw(0), -z.lambertw(-1)
    assert 0 < w0 < 1 < w1
    right = []
    for i in range(n+1):
        w = w0 + (w1-w0)*(1-(arb.pi()*i/n).cos())/2
        s = w-ell-1
        gap = s.exp()
        r2 = 2*(w-gap)
        if i in (0, n):
            assert r2.contains(0)
            r = arb(0)
        else:
            assert r2 > 0
            r = r2.sqrt()
        y = 1-w
        # Check the energy identity before printing or converting to binary64.
        left = 1-y-r*r/2
        value = -y-left.log()-ell
        assert left > 0 and value.contains(0) and abs(value) < arb("1e-26")
        assert left.overlaps(gap)
        assert not right or y < right[-1][1]
        right.append((r, y, s, gap))
    return right, w0


def tabulate(name, ell, samples, tikz):
    """Check (4.9) separately before and after rounding the display data."""
    vertices = re.findall(r"\((-?\d+\.\d{6}),(-?\d+\.\d{6})\)", tikz)
    assert len(vertices) == len(samples)
    rows = []
    gaps = []
    worst = arb(0)
    for i, ((r, y, s, gap), (x6, y6)) in enumerate(zip(samples, vertices)):
        fields = [v.str(38, radius=False) for v in (ell, s, r, y, gap)]
        rows.append("\t".join([name, str(i), *fields]))

        # Test the actual decimal strings which will be available for reuse.
        energy, t, x, z, d = map(arb, fields)
        assert d > 0 and abs(t.exp()/d-1) < arb("1e-35")
        assert abs(-z-d.log()-energy) < arb("1e-35")
        reconstructed = 1-z-x*x/2
        assert reconstructed > 0
        error = abs(-z-reconstructed.log()-energy)
        assert error < arb("1e-20")
        worst = max(worst, error.upper())
        assert abs(x-arb(x6)) < arb("5e-7") and abs(z-arb(y6)) < arb("5e-7")

        # Only the six-place drawing coordinates enter this exact sign test.
        X, Y = (int(Decimal(v)*10**6) for v in (x6, y6))
        gaps.append(2*10**12 - 2*10**6*Y - X*X)
    negatives = sum(g < 0 for g in gaps)
    zeros = [i for i, g in enumerate(gaps) if g == 0]
    expected = {"Low": (0, [], 525176000000),
                "High": (180, [0, 41, 599], -5838361)}
    assert (negatives, zeros, min(gaps)) == expected[name]
    print(f"  TSV: {len(rows)} positive gaps, max energy residual from (R,Y_2)"
          f" ~ {float(worst):.3g}, residual using exp(s) column < 1e-35")
    print(f"  TikZ only: {negatives} negative, {len(zeros)} zero at indices {zeros},"
          f" min(2*10^12 D) = {min(gaps)}")
    return rows


def polyline(name, style, points, closed=False):
    """Emit raw mathematical coordinates, not page or screen coordinates."""
    rows = [r"\def\Plot"+name+r"{\draw["+style+r"] plot coordinates {"]
    for i in range(0, len(points), 4):
        rows.append("  "+" ".join(f"({a:.6f},{b:.6f})" for a, b in points[i:i+4]))
    rows.append("}"+(" -- cycle" if closed else "")+";}")
    return "\n".join(rows)


def render():
    assert ctx.prec == 160
    print("Figure 2. Analytic formulas sampled at 160 bits. Six decimal coordinates.")
    print("Defects below compare a double mesh with linear interpolation in plot units.")
    points = [scalar(i) for i in range(2*N_SCALAR+1)]
    dx, dy = midpoint_defect(points)
    assert dx == 0 and dy < 0.00013
    print(f"Phi vs sqrt(ell): {N_SCALAR} chords, [0, 6.25], max midpoint error {dy:.3g}")
    rows = ["% Generated by checks/figures.py --write. Numeric illustrations only.",
            polyline("Phi", "diagnostic", points[::2])]
    table = ["oval\tindex\tell_mid\ts\tR\tY_2\texp_s"]
    for name, sign, a, b in ROOTS:
        assert sign*residual(a) < 0 < sign*residual(b)
        assert b-a < Fraction(1, 10**9)
        ell = enclose((a+b)/2)
        m, _, phi, _, _ = quantities(ell)
        assert abs(phi + arb(1)/4) < arb("1e-10")
        size = HALF_MESH[name]
        right, gap = oval(ell, 2*size)
        dx, dy = midpoint_defect([(float(r), float(y)) for r, y, _, _ in right])
        assert dx < 0.001 and dy < 0.001
        print(f"{name}: ell ~ {float(ell):.10f}, Z_2 ~ {float(m/64):.8f}, "
              f"sqrt(ell) ~ {float(ell.sqrt()):.6f}")
        print(f"  min gap before rounding ~ {float(gap):.5g}, "
              f"{2*size} chords, midpoint errors (R, Y_2) = ({dx:.3g}, {dy:.3g})")
        curve = right[::2] + [(-x, y, s, d) for x, y, s, d in right[-3:0:-2]]
        assert len(curve) == 2*size
        vertices = [(float(x), float(y)) for x, y, _, _ in curve]
        path = polyline(name, "oval"+name, vertices, True)
        table.extend(tabulate(name, ell, curve, path))
        rows.extend((r"\def\Root"+name+f"{{{float(ell.sqrt()):.6f}}}",
                     r"\def\Energy"+name+f"{{{float(ell):.4f}}}",
                     r"\def\Height"+name+f"{{{float(m/64):.5f}}}",
                     path))
    return {DATA: ("\n".join(rows)+"\n").encode("ascii"),
            SAMPLES: ("\n".join(table)+"\n").encode("ascii")}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for file, data in render().items():
        if args.write:
            file.write_bytes(data)
        assert file.read_bytes() == data, f"recompute and compare {file.name}"
        print(file.name, "SHA-256", sha256(data).hexdigest())
    print("PASS")
