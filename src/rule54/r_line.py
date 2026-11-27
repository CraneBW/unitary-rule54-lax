"""Univariate polynomial RLL certificates with one fixed spectral leg."""

from math import lcm
from flint import fmpq, fmpq_poly, fmpz_poly
from .charges import certificate
from .r_matrix import _join, verify_rll


def _integer_lax(block):
    forms = [(fmpq_poly(p), fmpq_poly(d)) for p, d in block["formulas"]]
    common = fmpq_poly([1])
    for _, den in forms:
        common *= den // common.gcd(den)
        common /= common.leading_coefficient()
    nums = [p * (common // d) for p, d in forms]
    scale = lcm(*(int(x.denominator) for p in nums for x in p))
    integer = [fmpz_poly([int(x * scale) for x in p]) for p in nums]
    return {(i, j): integer[k] for i, j, k in block["entries"]}


def verify_line(data):
    """Prove exact RLL by more integer evaluations than the residual degree."""
    block = certificate("rotation_" + data["s"].replace("/", "_"))["L"]
    variable = _integer_lax(block)
    v = fmpq(data["w_v"])
    fixed = [fmpq_poly(p)(v) / fmpq_poly(d)(v) for p, d in block["formulas"]]
    scale = lcm(*(int(x.denominator) for x in fixed))
    constant = {(i, j): (fixed[k] * scale).numerator for i, j, k in block["entries"]}
    rforms = [fmpz_poly(p) for p in data["formulas"]]
    rank_values = [fmpq_poly(p)(v) for p in data["formulas"]]
    diagonal = {(i, j): rank_values[k] for i, j, k in data["entries"] if rank_values[k]}
    scalar = diagonal.get((0, 0), 0)
    full_rank = bool(scalar) and diagonal == {(i, i): scalar for i in range(256)}
    degree = max(p.degree() for p in variable.values()) + max(
        p.degree() for p in rforms
    )
    for point in range(degree + 1):
        u = {ij: poly(point) for ij, poly in variable.items()}
        values = [p(point) for p in rforms]
        r = {(i, j): values[k] for i, j, k in data["entries"] if values[k]}
        if not verify_rll(_join(constant, u), _join(u, constant), r):
            return False, full_rank, degree
    return True, full_rank, degree
