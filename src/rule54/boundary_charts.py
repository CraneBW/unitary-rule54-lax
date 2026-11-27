"""Rational boundary charts of the elliptic surface when bc=0 or ad=0."""

from collections import defaultdict
from functools import lru_cache
from math import factorial
from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp

from .charges import certificate
from .complex_core import _weights, _radicand
from .core_curve import _Fraction, _system
from .deformation_lift import open_chain_potential
from .physical_dressing import _sector, cell_weight

_RING = fmpq_mpoly_ctx.get(("D", "v"))
_D, _V = _RING.gens()
_ZERO = _RING.constant(0)
_ONE = _RING.constant(1)


def _coordinates(axis):
    if axis == "x0":
        return _ZERO, _D, _D**2 - _D
    if axis == "p0":
        return _D, _ZERO, _D**2
    raise ValueError("Expected x0 or p0")


@lru_cache(maxsize=2)
def _data(axis):
    data = certificate("boundary_" + axis)
    polys = [
        _RING.from_dict({(i, j): fmpq(c) for i, j, c in row})
        for row in data["polynomials"]
    ]
    return data, polys


def boundary_tensors(axis, det, u):
    """The regular rational branch, with coordinate v=u/(det*E)."""
    det, u = map(sp.sympify, (det, u))
    _, _, e = _coordinates(axis)
    E = sp.sympify(str(e).replace("^", "**"), locals={"D": det})
    if not det * E:
        raise ValueError("Singular boundary coordinate")
    v = u / (det * E)
    data, polys = _data(axis)
    vals = [
        sum(
            (
                sp.Rational(str(c)) * det ** int(i) * v ** int(j)
                for (i, j), c in p.terms()
            ),
            sp.S.Zero,
        )
        for p in polys
    ]
    mats = []
    for name, size in (("L", 64), ("B", 32)):
        if any(vals[d] == 0 for _, _, _, d in data[name]):
            raise ValueError("Pole on the rational boundary fibre")
        mats.append(
            sp.SparseMatrix(
                size, size, {(i, j): vals[a] / vals[d] for i, j, a, d in data[name]}
            )
        )
    return tuple(mats)


def verify_boundary(axis):
    """Take exact transverse Laurent limits and verify regularity and the Q6 slope."""
    x, p, E = _coordinates(axis)
    core, polys = _weights()
    data, bpolys = _data(axis)

    def project(f):
        return f.compose(_D, E, _V)

    g = _radicand()
    root = project(g).sqrt()
    if root.subs({1: 0}) == -1:
        root = -root
    if root.subs({1: 0}) != 1:
        return False

    @lru_cache(maxsize=None)
    def coefficient(i, k):
        f = polys[i]
        for _ in range(k):
            f = f.derivative(1)
        return project(f) / factorial(k)

    roots = [_Fraction(root)]

    def root_coefficient(k):
        while len(roots) <= k:
            m = len(roots)
            deriv = g
            for _ in range(m):
                deriv = deriv.derivative(1)
            mixed = sum(
                (roots[j] * roots[m - j] for j in range(1, m)), _Fraction(_ZERO)
            )
            roots.append(
                (_Fraction(project(deriv) / factorial(m)) - mixed) / _Fraction(2 * root)
            )
        return roots[k]

    _, _, jets = _system()
    rows = data["L"] + data["B"]
    for idx, ((i, j, a, b, d), (bi, bj, n, den)) in enumerate(
        zip(core["L"] + core["B"], rows, strict=True)
    ):
        if (i, j) != (bi, bj):
            return False
        degree = 0
        while not coefficient(d, degree):
            degree += 1
        for k in range(degree + 1):
            numerator = _Fraction(coefficient(a, k)) + sum(
                (root_coefficient(t) * coefficient(b, k - t) for t in range(k + 1)),
                _Fraction(_ZERO),
            )
            if k < degree and numerator:
                return False
        if numerator / _Fraction(coefficient(d, degree)) != _Fraction(
            bpolys[n], bpolys[den]
        ):
            return False
        n0, d0 = [q.subs({1: 0}) for q in (bpolys[n], bpolys[den])]
        if not d0:
            return False
        orig = jets[0][idx]
        if n0 * orig.denominator.compose(x, p) != d0 * orig.numerator.compose(x, p):
            return False
        if idx < len(data["L"]):
            slope = jets[1][idx]
            dv = bpolys[n].derivative(1).subs({1: 0}) * d0 - n0 * bpolys[
                den
            ].derivative(1).subs({1: 0})
            if dv * slope.denominator.compose(
                x, p
            ) != _D * E * d0**2 * slope.numerator.compose(x, p):
                return False
    return True


def verify_diagonal_support():
    """Check all positive circuit exponents vanish on the triangular x=0 row, with the lift free."""
    data, polys = _data("x0")
    zero, one = _Fraction(_ZERO), _Fraction(_ONE)
    lax = {
        (i, j): _Fraction(polys[a], polys[d]) for i, j, a, d in data["L"] if polys[a]
    }
    basis = {}
    for a in range(16):
        p, i = divmod(a, 4)
        if not i % 2:
            basis[a, a] = one
        else:
            for b in range(16):
                raw = lax.get((b, 4 * p + i), zero)
                if _sector(a) == _sector(b) and raw:
                    basis[b, a] = raw
    aug = [
        [basis.get((i, j), zero) for j in range(16)]
        + [one if i == j else zero for j in range(16)]
        for i in range(16)
    ]
    for i in range(16):
        pivot = aug[i][i]
        if not pivot:
            return False
        aug[i] = [v / pivot for v in aug[i]]
        for q in range(16):
            if q != i and aug[q][i]:
                t = aug[q][i]
                aug[q] = [v - t * h for v, h in zip(aug[q], aug[i])]
    inverse = {
        (i, j): aug[i][16 + j] for i in range(16) for j in range(16) if aug[i][16 + j]
    }
    degrees = [open_chain_potential(k, 6) for k in range(64)]
    residual = defaultdict(lambda: zero)
    for (r, c), weight in lax.items():
        o, b0 = divmod(r, 16)
        a0, i = divmod(c, 4)
        for (b, bb), v in inverse.items():
            if bb != b0:
                continue
            for (aa, a), w in basis.items():
                if aa != a0:
                    continue
                zgrade = (
                    cell_weight(o, b // 4)
                    - cell_weight(a % 4, i)
                    + cell_weight(b // 4, b % 4)
                    - cell_weight(a // 4, a % 4)
                )
                if zgrade > 0:
                    grade = (
                        degrees[b]
                        - degrees[b0]
                        + degrees[r]
                        - degrees[c]
                        + degrees[a0]
                        - degrees[a]
                    )
                    key = o, b, a, i, grade
                    residual[key] += v * weight * w
    return not any(residual.values())


def verify_chart_domains():
    """The poles at the regular point and the complementary inverse chart."""
    from .complex_core import _D as d, _E as e

    core, polys = _weights()
    factors = set()
    for j in {row[-1] for row in core["L"] + core["B"]}:
        for f, _ in polys[j].subs({2: 0}).factor()[1]:
            factors.add(str(f))
    expected = [
        d,
        d - 1,
        d * d - e,
        d * d - d - e,
        d**3 + d * d * e - d * d - d * e - e * e,
    ]
    if factors != {str(v) for v in expected}:
        return False
    for axis in ("x0", "p0"):
        data, ps = _data(axis)
        factors = {
            str(f)
            for row in data["L"] + data["B"]
            for f, n in ps[row[-1]].subs({1: 0}).factor()[1]
        }
        if factors != {"D"}:
            return False
    D, p = sp.symbols("D p")
    h = D**2 * p - D**2 + D * p - p * p
    hi = p - D**2 + D * p - p * p
    if (
        sp.expand(h - hi - p * (D**2 - 1)) != 0
        or sp.factor(hi.subs(p, D**2) - D**3 * (1 - D)) != 0
        or h.subs(p, 1).expand() != D - 1
    ):
        return False
    a, b, c, g = sp.symbols("a b c d")
    ideal = sp.groebner([a * g - b * c - 1], a, b, c, g, domain=sp.QQ)
    native = certificate("det_plus_one")
    for ix in {den[0] for k in ("L", "B") for i, j, n, den in native[k]}:
        terms, m = native["coefficients"][ix]
        v = sum(a**i * b**j * c**k * g**ell * n for i, j, k, ell, n in terms) / m
        if ideal.reduce(v)[1] != 1:
            return False
    neg = certificate("det_minus_core")
    return all(
        neg["coefficients"][den[0]] == [[1], 0, 1]
        for k in ("L", "B")
        for i, j, n, den in neg[k]
    )
