"""Six-spin elliptic weights for F=(1,1,-x,p) and their exact polynomial checks."""

from functools import lru_cache
from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp

from .charges import certificate
from .core_curve import _system
from .deformation_lift import dressed_transfer
from .reconstruct import _bilinear_rows, _supports

_RING = fmpq_mpoly_ctx.get(("D", "E", "v"))
_D, _E, _V = _RING.gens()
_P = _D**2 - _E
_X = _D - _P
_U = _D * _E * _V
_ZERO = _RING.constant(0)
_ONE = _RING.constant(1)


def _pull(poly):
    return sum((c * _X ** int(i) * _P ** int(j) for (i, j), c in poly.terms()), _ZERO)


@lru_cache(maxsize=1)
def _radicand():
    def decode(terms):
        return sum((fmpq(c) * _X**i * _P**j for i, j, c in terms), _ZERO)

    result = _ZERO
    for i, (n, d) in enumerate(
        certificate("complex_core_quartic")["normalized_g_coefficients"]
    ):
        quotient, remainder = divmod(decode(n) * _U**i, decode(d))
        if remainder:
            raise ArithmeticError(
                "The chosen coordinates must clear the quartic denominator"
            )
        result += quotient
    return result


@lru_cache(maxsize=1)
def _weights():
    data = certificate("complex_core_elliptic")
    polynomials = [
        _RING.from_dict({(i, j, k): fmpq(c) for i, j, k, c in terms})
        for terms in data["polynomials"]
    ]
    return data, polynomials


def _coordinates(x, p, u):
    x, p, u = map(sp.sympify, (x, p, u))
    det = x + p
    e = det**2 - p
    if det == 0 or e == 0:
        raise ValueError("The coordinate chart requires det(F)*(det(F)^2-p) nonzero")
    return det, e, u / (det * e)


def _evaluator(variables):
    if all(z.is_Rational for z in variables):
        point = tuple(fmpq(int(z.p), int(z.q)) for z in variables)

        def evaluate(poly):
            v = poly(*point)
            return sp.Rational(int(v.numerator), int(v.denominator))

        return evaluate

    def evaluate(poly):
        return sum(
            (
                sp.Rational(str(c))
                * variables[0] ** int(i)
                * variables[1] ** int(j)
                * variables[2] ** int(k)
                for (i, j, k), c in poly.terms()
            ),
            sp.S.Zero,
        )

    return evaluate


def core_curve_value(x, p, u):
    """Value of the normalized quartic on the two-deformation chart."""
    return _evaluator(_coordinates(x, p, u))(_radicand())


def core_tensors(x, p, u, y=None):
    """Exact L and B. Omitting y selects the square root positive at the origin."""
    evaluate = _evaluator(_coordinates(x, p, u))
    g = evaluate(_radicand())
    if y is None:
        y = sp.sqrt(g)
    else:
        y = sp.sympify(y)
        if sp.cancel(y**2 - g) != 0:
            raise ValueError("The point must satisfy the normalized quartic")
    data, polys = _weights()
    values = [evaluate(poly) for poly in polys]
    result = []
    for name, size in (("L", 64), ("B", 32)):
        entries = {}
        for i, j, r, s, t in data[name]:
            if values[t] == 0:
                raise ValueError("This local coefficient chart has a pole at the point")
            entries[i, j] = (values[r] + y * values[s]) / values[t]
        result.append(sp.SparseMatrix(size, size, entries))
    return tuple(result)


def dressed_complex_transfer(n, params, u, y=None):
    """Transfer on the generic complex face obtained by the two explicit transports."""
    a, b, c, d = map(sp.sympify, params)
    if a == 0 or b == 0:
        raise ValueError("This deformation chart requires a and b nonzero")
    lax, _ = core_tensors(-b * c, a * d, u, y)
    return dressed_transfer(n, lax, a, sp.sqrt(1 / b))


def verify_core_regularity():
    """Verify L(0), the native Q6 tangent, and the inverse-gate normalization of B."""
    data, polys = _weights()
    positions = _supports()
    if any(
        [tuple(row[:2]) for row in data[name]] != expected
        for name, expected in zip(("L", "B"), positions)
    ):
        return False
    curve = _radicand()
    if curve.subs({2: 0}) != 1:
        return False
    yprime = curve.derivative(2).subs({2: 0}) / 2
    values = [poly.subs({2: 0}) for poly in polys]
    slopes = [poly.derivative(2).subs({2: 0}) for poly in polys]
    _, _, jet = _system()
    n = len(data["L"])
    for number, (i, j, a, b, d) in enumerate(data["L"] + data["B"]):
        origin = jet[0][number]
        if not values[d] or (values[a] + values[b]) * _pull(
            origin.denominator
        ) != values[d] * _pull(origin.numerator):
            return False
        if number < n:
            slope = jet[1][number]
            derivative = (
                slopes[a]
                + slopes[b]
                + yprime * values[b]
                - (slopes[d] if i == j else _ZERO)
            )
            if derivative * _pull(slope.denominator) != _D * _E * values[d] * _pull(
                slope.numerator
            ):
                return False
    return True


def verify_core_half():
    """Clear the denominators row by row and compare both coefficients over Q[D,E,v]."""
    data, polys = _weights()
    g = _radicand()
    gate = (_ONE, _ONE, -_X, _P, _ONE)
    lax, half = ([(a, b, d) for _, _, a, b, d in data[name]] for name in ("L", "B"))

    @lru_cache(maxsize=256)
    def common(denominators):
        den = _ONE
        for i in denominators:
            den = den * (polys[i] // den.gcd(polys[i]))
        return den

    rows = _bilinear_rows(True)
    if len(rows) != data["half_equation_endpoints"]:
        return False
    for terms in rows.values():
        nonzero = []
        for (i, j), c in terms.items():
            m = sum((v * w for v, w in zip(c, gate)), _ZERO)
            if m:
                nonzero.append((half[i], lax[j], m))
        dh = common(tuple(sorted({b[2] for b, _, _ in nonzero})))
        dl = common(tuple(sorted({local[2] for _, local, _ in nonzero})))
        even, odd, square = _ZERO, _ZERO, _ZERO
        for (a, b, d), (c, e, f), coef in nonzero:
            scale = coef * (dh // polys[d]) * (dl // polys[f])
            even += scale * (polys[a] * polys[c])
            square += scale * (polys[b] * polys[e])
            odd += scale * (polys[a] * polys[e] + polys[b] * polys[c])
        if even + g * square or odd:
            return False
    return True
