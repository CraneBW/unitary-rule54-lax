"""Closed tensors on the two determinant hypersurfaces ad-bc=±1."""

from collections import defaultdict
from functools import lru_cache
from flint import fmpq, fmpq_mpoly_ctx
import sympy as sp
from .charges import certificate
from .conservation import pad
from .rotation_lax import _horner, sparse_product

RING = fmpq_mpoly_ctx.get(("a", "b", "d", "w"))
A, B, D, W = RING.gens()


def _data(determinant):
    if determinant not in (-1, 1):
        raise ValueError("The determinant must equal one or minus one")
    return certificate("det_plus_one" if determinant == 1 else "det_minus_one")


def tensors(params, w, *, determinant=None):
    a, b, c, d = map(sp.sympify, params)
    face_determinant = sp.cancel(a * d - b * c)
    if determinant is None:
        determinant = face_determinant
    if face_determinant != determinant:
        raise ValueError(f"This formula requires ad-bc={determinant}")
    data = _data(determinant)
    values = [
        sum(
            (a**i * b**j * c**k * d**d_power * n for i, j, k, d_power, n in terms),
            sp.S.Zero,
        )
        / m
        for terms, m in data["coefficients"]
    ]
    w = sp.sympify(w)

    def tensor(name, size):
        out = {}
        for i, j, num, den in data[name]:
            top = _horner([values[q] for q in num], w)
            bottom = _horner([values[q] for q in den], w)
            if bottom == 0:
                raise ValueError("The spectral point is outside this denominator chart")
            out[i, j] = top / bottom
        return sp.SparseMatrix(size, size, out)

    return tensor("L", 64), tensor("B", 32)


@lru_cache(maxsize=4)
def cleared(name, determinant=-1):
    """Pull back to c=(ad-det)/b and clear all weight denominators exactly."""
    data = _data(determinant)
    values = []
    for terms, m in data["coefficients"]:
        # b^4 clears all negative Laurent exponents in every coefficient,
        # hence also in both the numerator and the denominator of every weight.
        coeff = RING.constant(0)
        for i, j, k, d_power, n in terms:
            coeff += (
                fmpq(n, m)
                * A**i
                * B ** (4 + j - k)
                * D**d_power
                * (A * D - determinant) ** k
            )
        values.append(coeff)
    numerators, denominators = {}, {}

    def pol(indices):
        v = RING.constant(0)
        for j in reversed(indices):
            v = v * W + values[j]
        return v

    common = RING.constant(1)
    for i, j, num, den in data[name]:
        key = tuple(den)
        if key not in denominators:
            dd = pol(den)
            denominators[key] = dd
            common *= dd // common.gcd(dd)
            common /= common.leading_coefficient()
        numerators[i, j] = pol(num), key
    scales = {key: common // dd for key, dd in denominators.items()}
    return {ij: v * scales[k] for ij, (v, k) in numerators.items()}, common


def verify_regular_jet(determinant=-1):
    """Independently check regularity, slope and B(0) in the exact quotient field."""
    from .charges import density
    from .model import face, embed

    data = _data(determinant)
    a, b, d = sp.symbols("a b d")
    c = (a * d - determinant) / b

    @lru_cache(maxsize=None)
    def val(i):
        terms, m = data["coefficients"][i]
        return (
            sum((a**p * b**q * c**r * d**s * v for p, q, r, s, v in terms), sp.S.Zero)
            / m
        )

    def origin(key):
        out, der = {}, {}
        for i, j, n, dd in data[key]:
            v, w = val(n[0]), val(dd[0])
            out[i, j] = v / w
            der[i, j] = (
                (val(n[1]) if len(n) > 1 else 0) * w
                - v * (val(dd[1]) if len(dd) > 1 else 0)
            ) / w**2
        return out, der

    def equal(x, y):
        return all(
            sp.cancel(x.get(k, 0) - y.get(k, 0)) == 0 for k in x.keys() | y.keys()
        )

    li, t = origin("L")
    half, _ = origin("B")
    inv = face(tuple(x / determinant for x in (d, -b, -c, a)))
    return (
        equal(li, {(i, i): 1 for i in range(64)}),
        equal(t, density((a, b, c, d)).todok()),
        equal(half, (embed(inv, 5, 0) * embed(inv, 5, 2)).todok()),
    )


def verify_half_step(determinant=-1):
    """Seven-spin identity as sparse polynomial rows over Q[a,b,d,w]."""
    lax, _ = cleared("L", determinant)
    b, _ = cleared("B", determinant)
    g = {(0, 0): A * B, (0, 2): B * B, (2, 0): A * D - determinant, (2, 2): D * B}
    g.update({(i ^ 2, i): B for i in (1, 3, 4, 5, 6, 7)})
    left_mid = sparse_product(pad(lax, 6, 0, 1), pad(g, 3, 4, 0))
    right_mid = sparse_product(pad(g, 3, 0, 4), pad(lax, 6, 1, 0))

    def rows(x):
        m = defaultdict(dict)
        for (i, j), value in x.items():
            m[i][i, j] = value
        return m

    left = rows(pad(b, 5, 2, 0))
    right = rows(right_mid)
    right_end = pad(b, 5, 0, 2)
    for i in range(128):
        if sparse_product(left[i], left_mid) != sparse_product(right[i], right_end):
            return False
    return True
