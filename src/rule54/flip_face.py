"""Factorized Lax and exchange operators on the whole monomial face a=d=0."""

import sympy as sp
from .model import embed, face


def _bonds(n, pairs, coupling):
    def entry(word):
        return sp.prod(
            1 + coupling * (-1) ** (((word >> (n - 1 - i)) ^ (word >> (n - 1 - j))) & 1)
            for i, j in pairs
        )

    return sp.SparseMatrix.diag(*(entry(word) for word in range(1 << n)))


def tensors(b, c, u):
    """Checked six-spin L and five-spin B, for bc nonzero."""
    b, c, u = map(sp.sympify, (b, c, u))
    if b * c == 0:
        raise ValueError(
            "The time intertwiner requires an invertible off-diagonal face"
        )
    coupling = 16 * (1 - b * c) * u
    inv = face((0, 1 / c, 1 / b, 0))
    b0 = embed(inv, 5, 0) * embed(inv, 5, 2)
    return _bonds(6, [(2, 4), (3, 5)], coupling), b0 * _bonds(5, [(2, 4)], coupling)


def exchange(b, c, v, u):
    """Eight-spin checked R(v,u) with R(u,u) equal to the identity."""
    b, c, v, u = map(sp.sympify, (b, c, v, u))
    k = 16 * (1 - b * c)
    pairs = [(2, 4), (3, 5), (4, 6), (5, 7)]
    a = _bonds(8, pairs, k * v)
    z = _bonds(8, pairs, k * u)
    return sp.SparseMatrix.diag(*(a[i, i] / z[i, i] for i in range(256)))
