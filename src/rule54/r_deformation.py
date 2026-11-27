"""Interpolation over the deformation at fixed distinct rational spectral points."""

from functools import lru_cache, reduce
from math import lcm
from flint import fmpq, fmpq_poly, fmpz, fmpz_poly
from .rotation_lax import cleared_tensor
from .r_surface import (
    cramer_from_blocks,
    setup,
    integer_samples,
    extrapolate,
    scalar_polynomial,
)
from .r_matrix import _join, verify_rll


@lru_cache(maxsize=3)
def spectral_block(w, family="rotation_family"):
    """Primitive integer polynomial numerator of L(s,w), for fixed rational w."""
    w = fmpq(w)
    entries, _ = cleared_tensor("L", family)
    pol = {}
    for ij, p in entries.items():
        coefficients = {}
        for (i, j), z in p.to_dict().items():
            i = int(i)
            coefficients[i] = coefficients.get(i, 0) + z * w ** int(j)
        pol[ij] = fmpq_poly(
            [coefficients.get(k, 0) for k in range(max(coefficients) + 1)]
        )
    common = reduce(lambda a, b: a.gcd(b), pol.values())
    pol = {ij: v // common for ij, v in pol.items()}
    scale = lcm(*(int(x.denominator) for v in pol.values() for x in v))
    return {ij: fmpz_poly([int(x * scale) for x in v]) for ij, v in pol.items()}


def local_s(block, s):
    vals = {ij: p(s) for ij, p in block.items()}
    scale = reduce(fmpz.gcd, vals.values(), fmpz(0))
    return {ij: v // scale for ij, v in vals.items() if v}


def verify(data, samples=None):
    """Prove RLL for variable s by the univariate root bound."""
    pu, pv = (spectral_block(data[k]) for k in ("w_u", "w_v"))
    deg = data["degree"]
    extra = max(v.degree() for v in pu.values()) + max(v.degree() for v in pv.values())
    den = scalar_polynomial(data["anchor"])
    start = data["first_s"]
    table = []
    for j, s in enumerate(range(start, start + deg + 1)):
        r = (
            cramer_from_blocks(local_s(pu, s), local_s(pv, s))
            if samples is None
            else samples[j]
        )
        table.append([den(s) * x for x in r])
    _, m = integer_samples(table)
    more = extrapolate(m, extra)
    _, _, _, keys = setup()
    for i in range(deg + extra + 1):
        mat, j = (m, i) if i <= deg else (more, i - deg - 1)
        r = {divmod(k, 256): mat[j, h] for h, k in enumerate(keys) if mat[j, h]}
        u, v = local_s(pu, start + i), local_s(pv, start + i)
        if not verify_rll(_join(v, u), _join(u, v), r):
            return False, i + start
    return True, deg + extra


def evaluate_at(data, s):
    """A value of the interpolating R, including outside the interpolation grid."""
    import sympy as sp

    s = sp.Rational(s)
    first, degree = data["first_s"], data["degree"]
    anchors = range(first, first + degree + 1)
    nodes = [int(s)] if s.is_Integer and int(s) in anchors else anchors
    den = scalar_polynomial(data["anchor"])
    u, v = (spectral_block(data[k]) for k in ("w_u", "w_v"))
    _, _, _, keys = setup()
    acc = [fmpq(0)] * len(keys)
    for t in nodes:
        factor = sp.prod((s - j) / (t - j) for j in anchors if j != t)
        weight = fmpq(int(factor.p), int(factor.q)) * den(t)
        row = cramer_from_blocks(local_s(u, t), local_s(v, t))
        acc = [x + weight * y for x, y in zip(acc, row)]
    return sp.SparseMatrix(
        256,
        256,
        {
            divmod(k, 256): sp.Rational(int(x.numerator), int(x.denominator))
            for k, x in zip(keys, acc)
            if x
        },
    )
