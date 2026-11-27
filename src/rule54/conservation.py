"""Polynomial continuity equation for Q6, using two seven-site half-step cones."""

from functools import lru_cache
import sympy as sp
from sympy.polys.rings import ring
from .charges import certificate, _formulas
from .model import PARAMETERS


def pad(matrix, width, left, right):
    return {
        (((k << width | i) << right) | t, ((k << width | j) << right) | t): v
        for (i, j), v in matrix.items()
        for k in range(1 << left)
        for t in range(1 << right)
    }


def difference(a, b, zero):
    return {
        key: v
        for key in a.keys() | b.keys()
        if (v := a.get(key, zero) - b.get(key, zero))
    }


def _trace_cell(matrix):
    out = {}
    for (i, j), v in matrix.items():
        if i % 4 == j % 4:
            key = i // 4, j // 4
            out[key] = out.get(key, 0) + v
    return {key: v / 4 for key, v in out.items() if v}


def _sandwich(matrix, center, forward, backward):
    target = 1 << (6 - center)
    controls = (target << 1) | (target >> 1)

    def actions(word, face, transpose):
        a, b, c, d, forced = face
        if word & controls:
            return ((word ^ target, forced),)
        if transpose:
            b, c = c, b
        return (
            (word & ~target, b if word & target else a),
            (word | target, d if word & target else c),
        )

    out = {}
    for (i, j), v in matrix.items():
        for k, x in actions(i, forward, False):
            for column, y in actions(j, backward, True):
                key = k, column
                out[key] = out.get(key, 0) + x * v * y
    return {key: v for key, v in out.items() if v}


@lru_cache(maxsize=1)
def continuity_certificate():
    """Return K and F over QQ[a,b,c,d] with K = F ⊗ I4 - I4 ⊗ F."""
    domain, a, b, c, d = ring("a,b,c,d", sp.QQ)
    delta = a * d - b * c
    a0, b0, c0, d0 = PARAMETERS
    scale = (a0 * d0 - b0 * c0) ** 3 / 16
    values = [domain.from_expr(sp.cancel(scale * x)) for x in _formulas("q3")]
    h = {(i, j): values[k] for i, j, k in certificate("q3")["entries"]}
    direct = (a, b, c, d, domain.one)
    adj = (d, -b, -c, a, delta)
    lhs, rhs = pad(h, 6, 1, 0), pad(h, 6, 0, 1)
    for center in (1, 3, 5):
        lhs = _sandwich(lhs, center, direct, adj)
        rhs = _sandwich(rhs, center, adj, direct)
    k = difference(pad(lhs, 7, 1, 0), pad(rhs, 7, 0, 1), domain.zero)
    f = {}
    traced = k
    for depth in range(1, 4):
        traced = _trace_cell(traced)
        for key, value in pad(traced, 8 - 2 * depth, 2 * (depth - 1), 0).items():
            f[key] = f.get(key, domain.zero) + value
    f = {key: value for key, value in f.items() if value}
    return k, f
