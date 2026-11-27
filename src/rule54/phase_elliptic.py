"""Elliptic six-spin weights on a phase line and a column-stochastic line."""

from collections import defaultdict
from functools import lru_cache
from .exact_jobs import exact_map
from flint import fmpq, fmpq_poly, fmpz_poly
import sympy as sp
from .charges import certificate, density
from .conservation import pad
from .local import multiply
from .model import face, embed


def _in_deformation(encoding):
    terms, den = encoding
    coefficients = defaultdict(dict)
    for i, j, n in terms:
        coefficients[j][i] = n
    return [
        fmpz_poly(
            [
                coefficients[j].get(i, 0)
                for i in range(max(coefficients[j], default=-1) + 1)
            ]
        )
        for j in range(max(coefficients, default=-1) + 1)
    ], den


PHASE = "balanced_phase_elliptic"
STOCHASTIC = "stochastic_quarter"


def _face(q, family):
    if family == PHASE:
        return (1, 1, -q, q)
    if family == STOCHASTIC:
        return (1 - q, sp.Rational(1, 4), q, sp.Rational(3, 4))
    raise ValueError("Unknown elliptic family")


@lru_cache(maxsize=2)
def _data(family=PHASE):
    data = certificate(family)
    return (
        data,
        [_in_deformation((f, 1)) for f in data["factors"]],
        [_in_deformation(data[k]) for k in ("curve_numerator", "curve_denominator")],
    )


def _specialize(encoding, q):
    coeff, den = encoding
    return fmpq_poly([p(q) for p in coeff]) / den


def _products(data, factors, scalar):
    values = []
    for n, d, powers in data["products"]:
        value = scalar(n, d)
        for i, power in powers:
            value *= factors[i] ** power
        values.append(value)
    return values


def _local_polynomials(q, family=PHASE):
    data, packed, curves = _data(family)
    factors = [_specialize(p, q) for p in packed]
    v = _products(data, factors, lambda n, d: fmpq_poly([fmpq(n, d)]))
    gn, gd = (_specialize(p, q) for p in curves)
    return data, v, gn / gd[0]


def phase_geometry(family=PHASE):
    """Normalized quartic, quartic discriminant and modular invariant over Q(q)."""
    q, u = sp.symbols("q u")
    base = certificate(family)

    def symbolic(block):
        vals, den = block
        return sum(n * q**i * u**j for i, j, n in vals) / den

    g = sp.cancel(
        symbolic(base["curve_numerator"]) / symbolic(base["curve_denominator"])
    )
    a, b, c, d, e = sp.Poly(g, u).all_coeffs()
    invariant = sp.factor(12 * a * e - 3 * b * d + c * c)
    disc = sp.factor(sp.discriminant(g, u))
    return g, disc, sp.factor(256 * invariant**3 / disc)


def phase_tensors(q, u, y, family=PHASE):
    """Evaluate L and B on the chart y²=G(q,u), using exact scalar expressions."""
    q, u, y = map(sp.sympify, (q, u, y))
    data = certificate(family)

    def value(enc):
        terms, den = enc
        return sum((n * q**i * u**j for i, j, n in terms), sp.S.Zero) / den

    gn, gd = [value(data[k]) for k in ("curve_numerator", "curve_denominator")]
    if gd == 0 or sp.cancel(y * y * gd - gn) != 0:
        raise ValueError("The supplied coordinates must lie on the affine curve")
    polys = _products(data, [value((f, 1)) for f in data["factors"]], sp.Rational)
    den = polys[data["common_denominator_index"]]
    if den == 0:
        raise ValueError("The formula has a denominator zero at this point")
    return tuple(
        sp.SparseMatrix(
            n, n, {(i, j): (polys[r] + y * polys[k]) / den for i, j, r, k in data[key]}
        )
        for n, key in ((64, "L"), (32, "B"))
    )


def verify_phase_node(q, family=PHASE):
    """Check the complete spectral function field and the regular jet at one q."""
    data, v, curve = _local_polynomials(q, family)
    den = v[data["common_denominator_index"]]
    if not den[0] or curve[0] != 1:
        return False
    lax, half = (
        {(i, j): (v[r], v[k]) for i, j, r, k in data[name]} for name in ("L", "B")
    )
    face_parameters = _face(q, family)
    gate = face(face_parameters)
    physical = {
        ij: (fmpq_poly([fmpq(int(x.p), int(x.q))]), fmpq_poly())
        for ij, x in gate.todok().items()
    }

    def prod(a, b):
        return multiply(a, b, curve)

    left = prod(pad(half, 5, 2, 0), prod(pad(lax, 6, 0, 1), pad(physical, 3, 4, 0)))
    right = prod(prod(pad(physical, 3, 0, 4), pad(lax, 6, 1, 0)), pad(half, 5, 0, 2))
    if left != right:
        return False

    def origin(entries, size):
        return sp.SparseMatrix(
            size,
            size,
            {
                ij: sp.Rational(str((a[0] + b[0]) / den[0]))
                for ij, (a, b) in entries.items()
            },
        )

    inverse = gate.inv()
    if origin(lax, 64) != sp.eye(64) or origin(half, 32) != embed(
        inverse, 5, 0
    ) * embed(inverse, 5, 2):
        return False
    slope = density(face_parameters)
    for (i, j), (a, b) in lax.items():
        h = slope[i, j]
        if (
            a[1] + b[1] + b[0] * curve[1] / 2 - (den[1] if i == j else 0)
            != fmpq(int(h.p), int(h.q)) * den[0]
        ):
            return False
    return set(slope.todok()) <= lax.keys()


def _verify_job(args):
    return verify_phase_node(*args)


def verify_phase(workers=4, family=PHASE):
    """Prove ALU, invertibility at the origin, the tangent and the curve invariants."""
    data, packed, curves = _data(family)
    q = sp.Symbol("q")

    def max_degree(enc):
        return max((p.degree() for p in enc[0]), default=-1)

    factor_degrees = list(map(max_degree, packed))
    local_degree = max(
        sum(factor_degrees[i] * n for i, n in powers)
        for scalar, _, powers in data["products"]
        if scalar
    )
    curve_degree = max(map(max_degree, curves))
    # Each term has one B, one L, at most one copy of G and one physical face.
    bound = 2 * local_degree + curve_degree + 1
    h = density(_face(q, family))
    rational = [sp.fraction(sp.cancel(x)) for x in h.values()]
    common = sp.lcm([d for _, d in rational])
    degrees = [sp.degree(common, q)] + [
        sp.degree(sp.cancel(n * common / d), q) for n, d in rational
    ]
    jet_bound = local_degree + curve_degree + max(degrees) + 2
    if bound != {PHASE: 83, STOCHASTIC: 169}[family] or jet_bound > bound:
        return False, 0
    _, disc, j = phase_geometry(family)
    if (
        not disc
        or sp.cancel(disc - sp.sympify(data["geometry"]["normalized_discriminant"]))
        != 0
        or sp.cancel(j - sp.sympify(data["geometry"]["j"])) != 0
    ):
        return False, 0
    jobs = [(i, family) for i in range(5, 5 + bound + 1)]
    return all(exact_map(_verify_job, jobs, workers)), len(jobs)
