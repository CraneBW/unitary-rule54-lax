"""Fixed-point curve and the published Lax tensor reduced to its quadratic field."""

import sympy as sp
from .charges import certificate


def _eval(coefficients, u):
    value = sp.S.Zero
    for c in reversed(coefficients):
        value = value * u + c
    return value


def fixed_curve(u):
    return _eval(certificate("fixed_lax")["g"], u)


def quartic_invariants(coefficients):
    """Ascending coefficients; discriminant of the polynomial and modular j."""
    e, d, c, b, a = map(sp.sympify, coefficients)
    i = 12 * a * e - 3 * b * d + c * c
    j = 72 * a * c * e + 9 * b * c * d - 27 * a * d * d - 27 * b * b * e - 2 * c**3
    disc = (4 * i**3 - j**2) / 27
    return i, j, disc, 256 * i**3 / disc


def fixed_lax(u, y):
    """The checked matrix at an affine point in the certificate's denominator chart."""
    z = certificate("fixed_lax")
    if u == 0 and y == z["y_at_zero"]:
        return fixed_lax_jet(0)[0]
    values = []
    for a, b, c in z["formulas"]:
        den = _eval(c, u)
        if den == 0:
            raise ValueError(
                "This affine formula has a pole or needs a local expansion"
            )
        values.append((_eval(a, u) + y * _eval(b, u)) / den)
    return sp.SparseMatrix(64, 64, {(i, j): values[k] for i, j, k in z["entries"]})


def _fixed_jet(name, size, order):
    """Taylor coefficients, not derivatives, on the branch y(0)>0."""
    z = dict(
        certificate("fixed_lax"),
        **{k: certificate(name)[k] for k in ("entries", "formulas")},
    )
    return quadratic_jet(z, size, order)


def quadratic_jet(z, size, order):
    if order < 0:
        raise ValueError("Taylor order must be nonnegative")
    shifts = [next(k for k, v in enumerate(c) if v) for _, _, c in z["formulas"]]
    y = [sp.Integer(z["y_at_zero"])]
    for k in range(1, order + max(shifts) + 1):
        gk = z["g"][k] if k < len(z["g"]) else 0
        y.append((gk - sum(y[m] * y[k - m] for m in range(1, k))) / (2 * y[0]))
    coefficients = []
    for (a, b, c), shift in zip(z["formulas"], shifts):

        def numerator(k):
            return (a[k] if k < len(a) else 0) + sum(
                b[m] * y[k - m] for m in range(min(k + 1, len(b)))
            )

        if any(numerator(k) for k in range(shift)):
            raise ArithmeticError("The selected branch is singular at the origin")
        expansion = []
        for k in range(order + 1):
            residual = numerator(k + shift) - sum(
                c[shift + m] * expansion[k - m]
                for m in range(1, min(k + 1, len(c) - shift))
            )
            expansion.append(sp.Rational(residual, c[shift]))
        coefficients.append(expansion)
    return [
        sp.SparseMatrix(
            size, size, {(i, j): coefficients[k][m] for i, j, k in z["entries"]}
        )
        for m in range(order + 1)
    ]


def fixed_lax_jet(order):
    return _fixed_jet("fixed_lax", 64, order)


def fixed_b_jet(order):
    return _fixed_jet("fixed_b", 32, order)


def tangent_point(coefficients, y0):
    """Fourth intersection with the quadratic osculating the regular branch."""
    g0, g1, g2, g3, g4 = map(sp.sympify, coefficients)
    y0 = sp.sympify(y0)
    if not y0 or y0**2 != g0:
        raise ValueError("The selected origin must be a regular nonbranch point")
    slope = g1 / (2 * y0)
    second = (g2 - slope * slope) / (2 * y0)
    if second * second == g4:
        raise ValueError("The fourth intersection is at infinity or indeterminate")
    x = (g3 - 2 * slope * second) / (second * second - g4)
    return x, y0 + slope * x + second * x * x
