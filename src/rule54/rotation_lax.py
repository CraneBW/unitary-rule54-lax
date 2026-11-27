"""Rational checked L and half-step B on the real-rotation slice."""

from collections import defaultdict
from functools import lru_cache
from math import lcm
from flint import fmpz_poly, fmpq_mpoly_ctx
import sympy as sp
from .charges import certificate
from .conservation import pad
from .model import rotation, reflection, face, embed

RING = fmpq_mpoly_ctx.get(("s", "w"))
S, W = RING.gens()


def chart(s):
    a = rotation(s)[0]
    return 32 * (3 + a * a), 4096 * a * a


def spectral_coordinate(s, w):
    alpha, beta = chart(s)
    return w / (1 + alpha * w + beta * w * w)


def rotation_curve(s, u):
    alpha, beta = chart(s)
    return (1 - alpha * u) ** 2 - 4 * beta * u * u


def _horner(values, x):
    out = sp.S.Zero
    for k in reversed(values):
        out = out * x + k
    return out


def tensors(s, w, *, family="rotation_family"):
    """Evaluate the checked L (64x64) and half-step B (32x32), exactly."""
    s, w = sp.sympify(s), sp.sympify(w)
    data = certificate(family)
    coeff = [_horner(p, s) / (m * (1 + s * s) ** k) for p, k, m in data["coefficients"]]

    def tensor(key, dimension):
        entries = {}
        for i, j, n, d in data[key]:
            num = _horner([coeff[k] for k in n], w)
            den = _horner([coeff[k] for k in d], w)
            if den == 0:
                raise ValueError("The point is outside the affine denominator chart")
            entries[i, j] = num / den
        return sp.SparseMatrix(dimension, dimension, entries)

    return tensor("L", 64), tensor("B", 32)


def intertwiner_a(s, w, *, family="rotation_family"):
    _, b = tensors(s, w, family=family)
    return embed(b, 6, 1) * embed(b, 6, 0)


@lru_cache(maxsize=4)
def cleared_tensor(name, family="rotation_family"):
    """An exact common polynomial denominator and all numerators in Q[s,w]."""
    data = certificate(family)
    coeff = [(fmpz_poly(p), k, m) for p, k, m in data["coefficients"]]
    base = fmpz_poly([1, 0, 1])

    @lru_cache(maxsize=None)
    def co(index, degree, scalar):
        p, k, m = coeff[index]
        return p * (base ** (degree - k)) * (scalar // m)

    def encode(ids, degree, scalar):
        return RING.from_dict(
            {
                (i, j): int(x)
                for j, idx in enumerate(ids)
                for i, x in enumerate(co(idx, degree, scalar))
                if x
            }
        )

    triples = []
    ds = {}
    common = RING.constant(1)
    for i, j, n, d in data[name]:
        indices = n + d
        degree = max(coeff[k][1] for k in indices)
        m = lcm(*(coeff[k][2] for k in indices))
        num = encode(n, degree, m)
        key = (tuple(d), degree, m)
        if key not in ds:
            den = encode(d, degree, m)
            ds[key] = den
            common *= den // common.gcd(den)
            common /= common.leading_coefficient()
        triples.append((i, j, num, key))
    multipliers = {key: common // den for key, den in ds.items()}
    out = {(i, j): num * multipliers[key] for i, j, num, key in triples}
    return out, common


def sparse_product(a, b):
    byrow = defaultdict(list)
    for (i, j), v in b.items():
        byrow[i].append((j, v))
    out = {}
    for (i, k), v in a.items():
        for j, w in byrow[k]:
            key = i, j
            tmp = v * w
            if key in out:
                tmp += out[key]
            if tmp:
                out[key] = tmp
            else:
                out.pop(key, None)
    return out


def verify_half_step(family="rotation_family"):
    """Coefficientwise proof over Q[s,w], including all 128x128 entries."""
    lax, _ = cleared_tensor("L", family)
    b, _ = cleared_tensor("B", family)
    g = {(0, 0): 1 - S * S, (0, 2): -2 * S, (2, 0): 2 * S, (2, 2): 1 - S * S}
    if family == "reflection_family":
        g[0, 2], g[2, 2] = 2 * S, S * S - 1
    g.update({(i ^ 2, i): 1 + S * S for i in (1, 3, 4, 5, 6, 7)})
    left = sparse_product(
        pad(b, 5, 2, 0), sparse_product(pad(lax, 6, 0, 1), pad(g, 3, 4, 0))
    )
    right = sparse_product(
        sparse_product(pad(g, 3, 0, 4), pad(lax, 6, 1, 0)), pad(b, 5, 0, 2)
    )
    return left == right


def verify_regular_jet(family="rotation_family"):
    """Compare both regular tensors and the first L coefficient over Q(s)."""
    data = certificate(family)
    s = sp.Symbol("s")

    @lru_cache(maxsize=None)
    def coefficient(index):
        polynomial, power, scale = data["coefficients"][index]
        return _horner(polynomial, s) / (scale * (1 + s * s) ** power)

    def origin(key):
        constant, derivative = {}, {}
        for i, j, numerator, denominator in data[key]:
            d0 = coefficient(denominator[0])
            n0 = coefficient(numerator[0])
            d1 = coefficient(denominator[1]) if len(denominator) > 1 else 0
            n1 = coefficient(numerator[1]) if len(numerator) > 1 else 0
            constant[i, j] = n0 / d0
            derivative[i, j] = (n1 * d0 - n0 * d1) / d0**2
        return constant, derivative

    def equal(left, right):
        return all(
            sp.cancel(left.get(k, 0) - right.get(k, 0)) == 0
            for k in left.keys() | right.keys()
        )

    from .charges import density

    lax, tangent = origin("L")
    half, _ = origin("B")
    params = reflection(s) if family == "reflection_family" else rotation(s)
    inverse = face(params if family == "reflection_family" else rotation(-s))
    reference = embed(inverse, 5, 0) * embed(inverse, 5, 2)
    return (
        equal(lax, {(i, i): 1 for i in range(64)}),
        equal(tangent, density(params).todok()),
        equal(half, reference.todok()),
    )


def spectral_y(s, w):
    first, second = chart(s)
    return (1 - second * w * w) / (1 + first * w + second * w * w)


def uniformizer(s, u, y):
    """The regular coordinate of the conic on the chart containing (0,+1)."""
    first, _ = chart(s)
    return 2 * u / (1 - first * u + y)


def lax_jet(s, order, *, family="rotation_family"):
    """Taylor coefficients at zero to any requested order on a rational slice."""
    if order < 0:
        raise ValueError("A Taylor order must be nonnegative")
    data = certificate(family)
    s = sp.sympify(s)
    co = [_horner(p, s) / (m * (1 + s * s) ** k) for p, k, m in data["coefficients"]]
    matrices = [{} for _ in range(order + 1)]
    for i, j, ni, di in data["L"]:
        num, den = [co[k] for k in ni], [co[k] for k in di]
        values = []
        for k in range(order + 1):
            x = num[k] if k < len(num) else 0
            x -= sum(den[h] * values[k - h] for h in range(1, min(k + 1, len(den))))
            values.append(x / den[0])
            if values[-1]:
                matrices[k][i, j] = values[-1]
    return [sp.SparseMatrix(64, 64, x) for x in matrices]
