"""Construct and certify an elliptic solution for a supplied rational deformation.

This chart fixes 27 linear coordinates at the regular point. A singular pivot,
changed degree, or failed polynomial identity is reported explicitly. Success
returns closed coefficients and an exact off-shell half-step verification.
"""

from collections import defaultdict
from functools import lru_cache
from math import gcd, lcm
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz
import sympy as sp
from .charges import certificate, density
from .elliptic import verify
from .jets import half_step_jet
from .curve import quartic_invariants


@lru_cache(maxsize=1)
def _supports():
    return tuple(
        sorted((i, j) for i, j, _ in certificate(name)["entries"])
        for name in ("fixed_lax", "fixed_b")
    )


def _embed_indices(matrix, width, left, right):
    return [
        ((((k << width) + i) << right) + t, (((k << width) + j) << right) + t, entry)
        for i, j, entry in matrix
        for k in range(1 << left)
        for t in range(1 << right)
    ]


def _paths(left, middle, right):
    by_middle, by_right = defaultdict(list), defaultdict(list)
    for i, j, k in middle:
        by_middle[i].append((j, k))
    for i, j, k in right:
        by_right[i].append((j, k))
    for i, j, k in left:
        for t, a in by_middle[j]:
            for c, h in by_right[t]:
                yield 128 * i + c, k, a, h


@lru_cache(maxsize=2)
def _bilinear_rows(full=False):
    lm, bm = _supports()
    lax_indices = [(i, j, k) for k, (i, j) in enumerate(lm)]
    b = [(i, j, k) for k, (i, j) in enumerate(bm)]
    g = [(0, 0, 0), (0, 2, 1), (2, 0, 2), (2, 2, 3)] + [
        (j ^ 2, j, 4) for j in (1, 3, 4, 5, 6, 7)
    ]
    selected = set(certificate("elliptic_pivots")["rows"])
    rows = defaultdict(lambda: defaultdict(lambda: [0] * 5))
    for row, i, j, k in _paths(
        _embed_indices(b, 5, 2, 0),
        _embed_indices(lax_indices, 6, 0, 1),
        _embed_indices(g, 3, 4, 0),
    ):
        if full or row in selected:
            rows[row][i, j][k] += 1
    for row, k, j, i in _paths(
        _embed_indices(g, 3, 0, 4),
        _embed_indices(lax_indices, 6, 1, 0),
        _embed_indices(b, 5, 0, 2),
    ):
        if full or row in selected:
            rows[row][i, j][k] -= 1
    return rows


def _rational(v):
    v = sp.Rational(v)
    return fmpq(int(v.p), int(v.q))


def _taylor(params, order):
    lm, bm = _supports()
    n = len(lm)
    pivots = certificate("elliptic_pivots")
    cols = pivots["columns"]
    coords = tuple(map(_rational, params))
    l0 = [fmpq(int(i == j)) for i, j in lm]
    h = density(params)
    l1 = [_rational(h[i, j]) for i, j in lm]

    def half(matrix):
        den = matrix.denominator(*coords)
        return [
            matrix.entries[ij](*coords) / den if ij in matrix.entries else fmpq(0)
            for ij in bm
        ]

    b0, b1 = map(half, half_step_jet(1))
    first = l1 + b1
    weights = (*coords, fmpq(1))
    equations, linear = [], []
    for row in pivots["rows"]:
        path = [
            (i, j, sum(x * y for x, y in zip(local, weights)))
            for (i, j), local in _bilinear_rows()[row].items()
        ]
        path = [(i, j, v) for i, j, v in path if v]
        equations.append(path)
        derivative = defaultdict(int)
        for i, j, v in path:
            derivative[j] += v * b0[i]
            derivative[n + i] += v * l0[j]
        linear.append([derivative[j] for j in cols])
    inv = fmpq_mat(linear).inv()
    initial_scale = lcm(*(int(v.denominator) for v in first))
    face_scale = lcm(*(int(v.denominator) for v in coords))
    inverse_scale = lcm(*(int(v.denominator) for v in inv.entries()))
    inverse_rows = [
        [
            (j, (inv[i, j] * inverse_scale).numerator)
            for j in range(len(cols))
            if inv[i, j]
        ]
        for i in range(len(cols))
    ]
    paths = [
        [(n + i, j, (v * face_scale).numerator) for i, j, v in row] for row in equations
    ]
    series = [[(v * initial_scale).numerator for v in first]]
    for degree in range(2, order + 1):
        rhs = [
            -sum(
                weight
                * sum(
                    series[k][i] * series[degree - 2 - k][j] for k in range(degree - 1)
                )
                for i, j, weight in path
            )
            for path in paths
        ]
        out = [fmpz(0)] * (n + len(bm))
        for col, row in zip(cols, inverse_rows):
            out[col] = sum(weight * rhs[k] for k, weight in row)
        series.append(out)
    scale = face_scale * inverse_scale
    return [l0 + b0] + [
        [fmpq(x, initial_scale**m * scale ** (m - 1)) for x in row]
        for m, row in enumerate(series, 1)
    ]


def _scalar_quadratic(root):
    # The scalar quadratic is monic in the coefficient of u*B^2.
    square = root * root
    rows = [
        [int(k == j) for j in range(4)]
        + [root[k - j] if k >= j else 0 for j in range(3)]
        + [square[k]]
        for k in range(8)
    ]
    values = fmpq_mat(rows).solve(
        fmpq_mat([[-square[k - 1] if k else 0] for k in range(8)])
    )
    solution = [values[j, 0] for j in range(8)] + [fmpq(1)]
    return (
        fmpq_poly(solution[:4]),
        fmpq_poly(solution[4:7]),
        fmpq_poly(solution[7:]),
    )


def candidate_curve(params):
    """Quartic selected by eight Taylor coefficients on the generic pivot chart.

    The full elliptic identity at an input is verified by reconstruct().
    """
    series = _taylor(tuple(map(sp.Rational, params)), 7)
    lm, bm = _supports()
    index = len(lm) + bm.index((0, 0))
    b = fmpq_poly([row[index] for row in series])
    p0, p1, p2 = _scalar_quadratic(b)
    g = p1 * p1 - 4 * p2 * p0
    return tuple(sp.Rational(str(c / g[0])) for c in g)


def _field_weights(series, degree):
    lm, bm = _supports()
    size = len(series)
    polys = [fmpq_poly(list(col)) for col in zip(*series)]
    root = polys[len(lm) + bm.index((0, 0))]
    p0, p1, p2 = _scalar_quadratic(root)
    scalar = lcm(*(int(x.denominator) for poly in (p0, p1, p2) for x in poly))
    g = (p1 * p1 - 4 * p2 * p0) * scalar**2
    y0 = (2 * p2[0] * root[0] + p1[0]) * scalar
    if y0 < 0:
        scalar, y0 = -scalar, -y0
    if y0.denominator != 1 or any(v.denominator != 1 for v in g):
        raise ArithmeticError("Quadratic root normalization is nonintegral")
    # Compute the common denominator D of a fixed linear combination F. At high
    # orders the polynomial part of D*F=P+Q*B drops out of the equations.
    aggregate = sum((p * ((j % 23) + 1) for j, p in enumerate(polys)), fmpq_poly())
    high = range(degree + 1, 3 * degree + 3)
    indices = tuple(high)[: 2 * degree + 1]
    coeff = fmpq_mat(
        [
            [root[k - j] for j in range(degree + 1)]
            + [-aggregate[k - j] for j in range(1, degree + 1)]
            for k in indices
        ]
    )
    solution = coeff.solve(fmpq_mat([[aggregate[k]] for k in indices]))
    den = fmpq_poly([1] + [solution[j, 0] for j in range(degree + 1, 2 * degree + 1)])
    products = [f * den for f in polys]
    high = range(degree + 1, 2 * degree + 2)
    toeplitz = fmpq_mat([[root[k - j] for j in range(degree + 1)] for k in high])
    solutions = toeplitz.solve(fmpq_mat([[f[k] for f in products] for k in high]))
    result = []
    for i, product in enumerate(products):
        q = fmpq_poly([solutions[j, i] for j in range(degree + 1)])
        remainder = product - q * root
        if any(remainder[k] for k in range(degree + 1, size)):
            raise ArithmeticError("Elliptic ansatz does not reproduce the input jet")
        p = fmpq_poly(remainder.coeffs()[: degree + 1])
        result.append((scalar * (2 * p2 * p - q * p1), q, 2 * scalar * p2 * den))
    return [int(x) for x in g], int(y0), result


def _encode(weights, indices):
    formulas, entries, table = [], [], {}
    for (p, q, d), (i, j) in zip(weights, indices, strict=True):
        div = p.gcd(q).gcd(d)
        polys = p // div, q // div, d // div
        scale = lcm(*(int(x.denominator) for poly in polys for x in poly))
        encoded = tuple(tuple(int(x * scale) for x in poly) for poly in polys)
        unit = gcd(*(x for poly in encoded for x in poly))
        if encoded[2][-1] < 0:
            unit = -unit
        encoded = tuple(tuple(x // unit for x in poly) for poly in encoded)
        if encoded not in table:
            table[encoded] = len(formulas)
            formulas.append([list(poly) for poly in encoded])
        entries.append([i, j, table[encoded]])
    return {"formulas": formulas, "entries": entries}


def reconstruct(params, degree=32):
    """Return a verified rational-face certificate or raise on a chart obstruction.

    degree bounds max(deg P,deg Q,deg D) before converting the B00 generator
    to y. Successful output is checked in the full function field.
    """
    params = tuple(map(sp.Rational, params))
    if len(params) != 4 or degree < 1:
        raise ValueError("Expected four rational face entries and a positive degree")
    try:
        series = _taylor(params, 3 * degree + 9)
        g, y0, weights = _field_weights(series, degree)
    except ZeroDivisionError as exc:
        raise ValueError(
            "The selected regular or elliptic interpolation chart is singular"
        ) from exc
    lm, bm = _supports()
    result = {
        "params": list(map(str, params)),
        "g": g,
        "y_at_zero": y0,
        "encoding": "(A+B*y)/D; ascending integer coefficients",
        "L": _encode(weights[: len(lm)], lm),
        "B": _encode(weights[len(lm) :], bm),
    }
    if not all(verify(result)):
        raise ArithmeticError(
            "The full quadratic-field half-step or the regular tangent failed"
        )
    _, _, disc, j = quartic_invariants(g)
    result["geometry"] = {
        "genus": 1 if disc else None,
        "discriminant": str(disc),
        "j": str(j) if disc else None,
    }
    return result
