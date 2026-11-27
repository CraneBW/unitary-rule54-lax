"""Polynomial spectral rows on rank-one faces, with a separate tangent normalization."""

from collections import defaultdict
from functools import lru_cache

from flint import fmpq_mpoly_ctx
import sympy as sp

from .boundary import boundary_matrix
from .charges import polynomial_density
from .complex_core import _radicand, _weights


def singular_density(params):
    """Four entries of minus adj(F), placed in the six-spin space on det(F)=0."""
    a, b, c, d = map(sp.sympify, params)
    if sp.cancel(a * d - b * c) != 0:
        raise ValueError("The rank-one chart requires det(F)=0")
    return sp.SparseMatrix(64, 64, {(24, 6): -d, (24, 22): b, (26, 6): c, (26, 22): -a})


def singular_lax(params, u):
    """Regular polynomial L=I+u*h on the singular face."""
    return sp.SparseMatrix.eye(64) + sp.sympify(u) * singular_density(params)


def singular_r(params, v, u):
    """Polynomial exchange of determinant one; the inverse word correction is cubic-nilpotent."""
    lu, lv = singular_lax(params, u), singular_lax(params, v)
    eye = sp.SparseMatrix.eye(256)
    word = boundary_matrix(lu, lv)
    correction = boundary_matrix(lv, lu) - eye
    return word * (eye - correction + correction**2)


def verify_singular_limit():
    """Set v=D²w in the elliptic weights and take every D-adic leading term exactly."""
    ring = fmpq_mpoly_ctx.get(("E", "w"))
    e, w = ring.gens()
    zero, one = ring.constant(0), ring.constant(1)
    data, polys = _weights()

    def coefficients(poly):
        powers = defaultdict(dict)
        for (i, j, k), value in poly.terms():
            powers[int(i + 2 * k)][int(j), int(k)] = value
        return {degree: ring.from_dict(values) for degree, values in powers.items()}

    @lru_cache(maxsize=None)
    def parts(index):
        return coefficients(polys[index])

    g = coefficients(_radicand())
    if g.get(0) != one:
        return False

    @lru_cache(maxsize=None)
    def root(degree):
        if degree == 0:
            return one
        cross = sum((root(i) * root(degree - i) for i in range(1, degree)), zero)
        return (g.get(degree, zero) - cross) / 2

    sigma = {(24, 6): e, (24, 22): one, (26, 6): -e, (26, 22): -one}
    for i, j, a, b, d in data["L"]:
        den = parts(d)
        order = min(den)
        for degree in range(order + 1):
            num = parts(a).get(degree, zero) + sum(
                (
                    value * root(degree - k)
                    for k, value in parts(b).items()
                    if k <= degree
                ),
                zero,
            )
            if degree < order and num:
                return False
        wanted = (one if i == j else zero) - 64 * e**4 * w * sigma.get((i, j), zero)
        if num != den[order] * wanted:
            return False
    return True


def verify_singular_density():
    """The primitive polynomial normalization restricts to 4*d³ times this row tangent."""
    p, q, r, s = sp.symbols("p q r s")
    face = p * q, p * s, r * q, r * s
    residual = polynomial_density(face) - 4 * face[3] ** 3 * singular_density(face)
    return all(sp.cancel(value) == 0 for value in residual.values())


def verify_singular_exchanges():
    """All 10-spin RLL and 12-spin braid entries over the rank-one polynomial ring."""
    from flint import fmpz_mpoly_ctx
    from .conservation import pad
    from .rotation_lax import sparse_product

    names = ("p", "q", "r", "t", "x", "y", "z")
    p, q, r, t, x, y, z = symbols = sp.symbols(" ".join(names))
    ring = fmpz_mpoly_ctx.get(names)
    face = p * q, p * t, r * q, r * t

    def convert(matrix):
        return {
            key: ring.from_dict({e: int(v) for e, v in sp.Poly(h, *symbols).terms()})
            for key, h in matrix.todok().items()
        }

    def triple(a, b, c):
        return sparse_product(a, sparse_product(b, c))

    lu, lv = singular_lax(face, x), singular_lax(face, y)
    nilpotent = convert(boundary_matrix(lu, lv) - sp.SparseMatrix.eye(256))
    if triple(nilpotent, nilpotent, nilpotent):
        return False
    xy, xz, yz = (convert(singular_r(face, i, j)) for i, j in ((x, y), (x, z), (y, z)))
    lx, ly = convert(lu), convert(lv)
    if triple(pad(xy, 8, 2, 0), pad(lx, 6, 0, 4), pad(ly, 6, 4, 0)) != triple(
        pad(ly, 6, 0, 4), pad(lx, 6, 4, 0), pad(xy, 8, 0, 2)
    ):
        return False
    return triple(pad(xy, 8, 4, 0), pad(xz, 8, 0, 4), pad(yz, 8, 4, 0)) == triple(
        pad(yz, 8, 0, 4), pad(xz, 8, 4, 0), pad(xy, 8, 0, 4)
    )
